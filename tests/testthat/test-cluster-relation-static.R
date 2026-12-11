testthat::skip_on_cran()

.cluster_static_fixture <- function() {
  set.seed(1603)
  n_marker <- 47L
  genotype <- matrix(
    sample(c(0, 1, 2, NA_real_), 6L * n_marker, replace = TRUE,
           prob = c(0.3, 0.45, 0.2, 0.05)),
    nrow = 6L,
    dimnames = list(paste0("C", 1:6), paste0("M", seq_len(n_marker)))
  )
  genotype[, 7L] <- NA_real_
  genotype[1:2, 11L] <- NA_real_
  list(
    genotype = genotype,
    population_af = seq(0.11, 0.89, length.out = n_marker),
    error_rate = rep(c(0.005, 0.02, 0.05), length.out = n_marker),
    ref_sib_contamination = 0.03,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L
  )
}

.cluster_static <- function(fixture) {
  .sibling_static_thunk(
    n_marker = ncol(fixture$genotype),
    marker_id = colnames(fixture$genotype),
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = fixture$ref_sib_contamination
  )
}

.cluster_pair <- function(fixture, left_id, right_id, static = NULL) {
  pair_relation <- getFromNamespace(
    ".cluster_pair_relation", test_pkg_name() # nolint: object_usage_linter. # Supplied by helper-package.R.
  )
  pair_relation(
    genotype = fixture$genotype,
    left_id = left_id,
    right_id = right_id,
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = fixture$ref_sib_contamination,
    ref_sib_mislabel_prior = fixture$ref_sib_mislabel_prior,
    max_bundle_states = fixture$max_bundle_states,
    static = static
  )
}

.cluster_form <- function(fixture, static = NULL) {
  form_cluster <- getFromNamespace(
    ".cso_form_cluster", test_pkg_name() # nolint: object_usage_linter. # Supplied by helper-package.R.
  )
  form_cluster(
    genotype = fixture$genotype,
    ref_sib_id = "C1",
    pool = paste0("C", 2:6),
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = fixture$ref_sib_contamination,
    ref_sib_mislabel_prior = fixture$ref_sib_mislabel_prior,
    max_bundle_states = fixture$max_bundle_states,
    min_effective_markers = 1L,
    min_tests = 1L,
    static = static
  )
}

.cluster_scores <- function(fixture, static = NULL) {
  cluster_scores <- getFromNamespace(
    ".cso_cluster_scores", test_pkg_name() # nolint: object_usage_linter. # Supplied by helper-package.R.
  )
  cluster_scores(
    genotype = fixture$genotype,
    member_ids = paste0("C", 1:5),
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = fixture$ref_sib_contamination,
    cavity = TRUE,
    static = static
  )
}

.cluster_indirect <- function(fixture, static = NULL) {
  parent_entries <- list(
    F0 = list(family_id = "F0", sire_id = "S0", dam_id = NA_character_),
    F1 = list(family_id = "F1", sire_id = "S0", dam_id = "D1")
  )
  reference_check <- list(ref_sibs = data.frame(
    individual_id = c("C5", "C6"),
    recorded_family = c("F1", "F1"),
    status = c("CONFIRMED", "CONFIRMED"),
    stringsAsFactors = FALSE
  ))
  indirect_parentage <- getFromNamespace(
    ".cso_indirect_parentage", test_pkg_name() # nolint: object_usage_linter. # Supplied by helper-package.R.
  )
  indirect_parentage(
    family_id = "F0",
    cluster_ids = paste0("C", 1:4),
    parent_entries = parent_entries,
    reference_check = reference_check,
    genotype = fixture$genotype,
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = fixture$ref_sib_contamination,
    ref_sib_mislabel_prior = fixture$ref_sib_mislabel_prior,
    max_bundle_states = fixture$max_bundle_states,
    tau_relation_bf = log(10),
    min_effective_markers = 1L,
    static = static
  )
}

.cluster_expect_strict <- function(observed, expected) {
  testthat::expect_true(
    identical(observed, expected, num.eq = FALSE, single.NA = FALSE)
  )
  testthat::expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
}

test_that("cluster relations share static marker tables without changing any bits", {
  fixture <- .cluster_static_fixture()
  pairs <- list(c("C1", "C2"), c("C1", "C3"), c("C2", "C4"))
  reference <- lapply(pairs, function(pair) {
    .cluster_pair(fixture, pair[[1L]], pair[[2L]])
  })
  inner <- .cluster_static(fixture)
  reads <- integer(ncol(fixture$genotype))
  shared <- function(marker) {
    reads[[marker]] <<- reads[[marker]] + 1L
    inner(marker)
  }
  attributes(shared) <- attributes(inner)

  observed <- lapply(pairs, function(pair) {
    .cluster_pair(fixture, pair[[1L]], pair[[2L]], static = shared)
  })
  for (index in seq_along(observed)) {
    .cluster_expect_strict(observed[[index]], reference[[index]])
  }
  entries <- environment(inner)$entries
  expected_built <- unname(which(!apply(is.na(fixture$genotype), 2L, all)))
  expected_reads <- Reduce(`+`, lapply(pairs, function(pair) {
    2L * (colSums(!is.na(fixture$genotype[pair, , drop = FALSE])) > 0L)
  }))
  expect_identical(which(!vapply(entries, is.null, logical(1))), expected_built)
  expect_identical(reads, unname(expected_reads))
  expect_identical(reads[[7L]], 0L)
  expect_identical(reads[[11L]], 4L)
  pair_reads <- reads

  .cluster_expect_strict(
    .cluster_form(fixture, static = shared),
    .cluster_form(fixture)
  )
  .cluster_expect_strict(
    .cluster_scores(fixture, static = shared),
    .cluster_scores(fixture)
  )
  .cluster_expect_strict(
    .cluster_indirect(fixture, static = shared),
    .cluster_indirect(fixture)
  )
  expect_identical(environment(inner)$entries, entries)
  expect_gt(sum(reads), sum(pair_reads))
})

test_that("cluster helpers preserve uncached behavior and lazy all-missing markers", {
  fixture <- .cluster_static_fixture()
  fixture$genotype[, ] <- NA_real_
  static <- .cluster_static(fixture)
  expect_null(environment(static)$entries[[1L]])

  .cluster_expect_strict(
    .cluster_pair(fixture, "C1", "C2", static = static),
    .cluster_pair(fixture, "C1", "C2")
  )
  expect_true(all(vapply(environment(static)$entries, is.null, logical(1))))

  .cluster_expect_strict(
    .cluster_form(fixture, static = static),
    .cluster_form(fixture)
  )
  expect_true(all(vapply(environment(static)$entries, is.null, logical(1))))
})
