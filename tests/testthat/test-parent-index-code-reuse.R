testthat::skip_on_cran()

.index_reuse_fixture <- function(n_marker = 19L) {
  sire_pool <- list(
    S1 = rep(c(0, 1, 2, NA_real_), length.out = n_marker),
    S2 = rep(c(2, 1, 0, 1), length.out = n_marker),
    S3 = rep(c(1, NA_real_, 0, 2), length.out = n_marker)
  )
  dam_pool <- list(
    D1 = rep(c(1, 0, 2, NA_real_), length.out = n_marker),
    D2 = rep(c(0, 2, 1, 0), length.out = n_marker),
    D3 = rep(c(2, NA_real_, 1, 0), length.out = n_marker)
  )
  sire_id <- c("S1", "S1", "S2", NA_character_, "missing", "S3")
  dam_id <- c("D1", "D1", NA_character_, "D2", "D3", "D3")
  list(
    n_marker = n_marker,
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    table = data.frame(sire_id = sire_id, dam_id = dam_id, stringsAsFactors = FALSE),
    sire_genotypes = lapply(sire_id, function(id) {
      if (.has_id(id)) sire_pool[[id]] else NULL
    }),
    dam_genotypes = lapply(dam_id, function(id) {
      if (.has_id(id)) dam_pool[[id]] else NULL
    })
  )
}

.index_reuse_codes <- function(fixture) {
  list(
    sire = .parent_candidate_codes(
      fixture$table$sire_id, fixture$sire_pool, fixture$n_marker
    ),
    dam = .parent_candidate_codes(
      fixture$table$dam_id, fixture$dam_pool, fixture$n_marker
    )
  )
}

.index_reuse_usage <- function(fixture, codes = NULL, include_missing = FALSE) {
  pair_usage <- getFromNamespace(
    ".parent_pair_usage", test_pkg_name() # nolint: object_usage_linter. # Supplied by helper-package.R.
  )
  arguments <- list(
    sire_genotypes = fixture$sire_genotypes,
    dam_genotypes = fixture$dam_genotypes,
    n_marker = fixture$n_marker,
    include_missing = include_missing
  )
  if (!is.null(codes)) {
    arguments$sire_codes <- codes$sire
    arguments$dam_codes <- codes$dam
  }
  do.call(pair_usage, arguments)
}

.index_reuse_expect_same <- function(observed, expected) {
  testthat::expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE))
  testthat::expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
}

test_that("precomputed parent codes preserve usage and eliminate repeated encoding", {
  withr::local_options(sibswift.candidate_kernel = "R")
  fixture <- .index_reuse_fixture()
  codes <- .index_reuse_codes(fixture)
  expected <- .index_reuse_usage(fixture, include_missing = TRUE)
  original <- .encode_parent_code
  calls <- 0L
  testthat::local_mocked_bindings(
    .encode_parent_code = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = test_pkg_name()
  )

  observed <- .index_reuse_usage(fixture, codes, include_missing = TRUE)
  .index_reuse_expect_same(observed, expected)
  testthat::expect_identical(calls, 2L)

  calls <- 0L
  raw <- .index_reuse_usage(fixture, include_missing = TRUE)
  .index_reuse_expect_same(raw, expected)
  testthat::expect_identical(calls, 2L * nrow(fixture$table) + 2L)
})

test_that("coded usage preserves empty, missing-only, and zero-marker inputs", {
  for (backend in c("cpp", "R")) {
    withr::local_options(sibswift.candidate_kernel = backend)
    for (n_marker in c(0L, 7L)) {
      fixture <- .index_reuse_fixture(n_marker)
      for (include_missing in c(FALSE, TRUE)) {
        .index_reuse_expect_same(
          .index_reuse_usage(fixture, .index_reuse_codes(fixture), include_missing),
          .index_reuse_usage(fixture, include_missing = include_missing)
        )
      }
    }

    fixture <- .index_reuse_fixture()
    fixture$table <- data.frame(
      sire_id = c(NA_character_, "missing"),
      dam_id = c(NA_character_, NA_character_),
      stringsAsFactors = FALSE
    )
    fixture$sire_genotypes <- list(NULL, NULL)
    fixture$dam_genotypes <- list(NULL, NULL)
    .index_reuse_expect_same(
      .index_reuse_usage(fixture, .index_reuse_codes(fixture), TRUE),
      .index_reuse_usage(fixture, include_missing = TRUE)
    )

    empty <- fixture
    empty$table <- fixture$table[0L, , drop = FALSE]
    empty$sire_genotypes <- list()
    empty$dam_genotypes <- list()
    .index_reuse_expect_same(
      .index_reuse_usage(empty, .index_reuse_codes(empty), TRUE),
      .index_reuse_usage(empty, include_missing = TRUE)
    )
  }
})

test_that("coded usage rejects incomplete or misaligned code inputs", {
  withr::local_options(sibswift.candidate_kernel = "cpp")
  fixture <- .index_reuse_fixture()
  codes <- .index_reuse_codes(fixture)
  pair_usage <- getFromNamespace(
    ".parent_pair_usage", test_pkg_name() # nolint: object_usage_linter. # Supplied by helper-package.R.
  )
  testthat::expect_error(
    pair_usage(
      fixture$sire_genotypes, fixture$dam_genotypes, fixture$n_marker,
      sire_codes = codes$sire
    ),
    "is.null"
  )
  testthat::expect_error(
    pair_usage(
      fixture$sire_genotypes, fixture$dam_genotypes, fixture$n_marker,
      sire_codes = codes$sire[-1L], dam_codes = codes$dam
    ),
    "length"
  )
  testthat::expect_error(
    pair_usage(
      fixture$sire_genotypes, fixture$dam_genotypes, fixture$n_marker,
      sire_codes = codes$sire, dam_codes = codes$dam[-1L]
    ),
    "length"
  )
  invalid <- codes
  invalid$sire[[1L]][1L] <- NA_integer_
  testthat::expect_error(
    .index_reuse_usage(fixture, invalid),
    "1[.]{2}4"
  )
  invalid <- codes
  invalid$sire[[1L]] <- invalid$sire[[1L]][-1L]
  testthat::expect_error(
    .index_reuse_usage(fixture, invalid),
    "one entry per marker"
  )
})

test_that("ordinary and zero-parent scoring reuse codes without changing results", {
  withr::local_options(sibswift.candidate_kernel = "R")
  n_marker <- 30L
  sire_pool <- list(
    S1 = rep(c(0, 1, 2), length.out = n_marker),
    S2 = rep(c(1, 2, 0), length.out = n_marker)
  )
  dam_pool <- list(
    D1 = rep(c(1, 0, 2), length.out = n_marker),
    D2 = rep(c(2, 1, 0), length.out = n_marker)
  )
  genotype <- rbind(
    S1 = sire_pool$S1,
    S2 = sire_pool$S2,
    D1 = dam_pool$D1,
    D2 = dam_pool$D2,
    C1 = sire_pool$S1,
    C2 = sire_pool$S2
  )
  parent <- list(
    family_id = "F1", sire_id = "S1", dam_id = "D1",
    sire_geno = sire_pool$S1, dam_geno = dam_pool$D1
  )
  population_af <- rep(0.35, n_marker)
  error_rate <- rep(0.01, n_marker)
  spec <- .bundle_state_spec(
    genotype, "C1", 1, population_af, error_rate,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    enumerate_states = FALSE
  )
  control <- list(
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    max_parent_pairs = 100L
  )
  original <- .parent_index_pair
  calls <- 0L
  testthat::local_mocked_bindings(
    .parent_index_pair = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = test_pkg_name()
  )
  ordinary <- .score_parent_candidates(
    genotype, parent, spec, sire_pool, dam_pool, control,
    completion_search = FALSE
  )
  testthat::expect_identical(calls, 2L)
  testthat::expect_true(is.list(ordinary$results))
  testthat::expect_true(nrow(ordinary$table) > 0L)

  calls <- 0L
  zero <- .search_0p_family(
    family_id = "F0",
    genotype = genotype,
    ref_sibs = data.frame(
      individual_id = c("C1", "C2"), family_id = c("F0", "F0"), weight = 1
    ),
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    ref_sib_mislabel_prior = 0.05,
    max_parent_pairs = 100L,
    max_bundle_states = 4096L
  )
  testthat::expect_identical(calls, 0L)
  testthat::expect_identical(nrow(zero), 1L)
  testthat::expect_identical(zero$status, "PROVISIONAL_PARENT_PAIR")
  testthat::expect_true(is.finite(zero$corrected_log_bf))
  ordinary_r <- ordinary
  zero_r <- zero

  withr::local_options(sibswift.candidate_kernel = "cpp")
  calls <- 0L
  ordinary <- .score_parent_candidates(
    genotype, parent, spec, sire_pool, dam_pool, control,
    completion_search = FALSE
  )
  testthat::expect_identical(calls, 1L)
  calls <- 0L
  zero <- .search_0p_family(
    family_id = "F0",
    genotype = genotype,
    ref_sibs = data.frame(
      individual_id = c("C1", "C2"), family_id = c("F0", "F0"), weight = 1
    ),
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    ref_sib_mislabel_prior = 0.05,
    max_parent_pairs = 100L,
    max_bundle_states = 4096L
  )
  testthat::expect_identical(calls, 0L)
  .index_reuse_expect_same(ordinary, ordinary_r)
  .index_reuse_expect_same(zero, zero_r)
})
