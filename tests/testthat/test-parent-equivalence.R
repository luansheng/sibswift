testthat::skip_on_cran()

.parent_equivalence_legacy <- function(parent_entries, family_ids) {
  group <- seq_along(family_ids)
  if (length(family_ids) >= 2L) {
    for (left in seq_len(length(family_ids) - 1L)) {
      for (right in seq.int(left + 1L, length(family_ids))) {
        if (.same_parent_pair(
          parent_entries[[family_ids[[left]]]],
          parent_entries[[family_ids[[right]]]]
        )) {
          old_group <- group[[right]]
          new_group <- min(group[[left]], group[[right]])
          group[group == old_group | group == group[[left]]] <- new_group
        }
      }
    }
  }
  unique_group <- unique(group)
  group_id <- stats::setNames(
    paste0("EQ", sprintf("%03d", seq_along(unique_group))),
    unique_group
  )
  equivalence_id <- unname(group_id[as.character(group)])
  equivalence_set <- vapply(seq_along(family_ids), function(ii) {
    paste(sort(family_ids[group == group[[ii]]]), collapse = "|")
  }, character(1))
  group_size <- vapply(group, function(value) sum(group == value), integer(1))
  data.frame(
    family_id = family_ids,
    equivalence_id = equivalence_id,
    equivalence_set = equivalence_set,
    family_identifiable = group_size == 1L,
    stringsAsFactors = FALSE
  )
}

.parent_test_entry <- function(sire_id, dam_id, sire_geno, dam_geno) {
  list(
    family_id = "F",
    sire_id = sire_id,
    dam_id = dam_id,
    sire_geno = sire_geno,
    dam_geno = dam_geno
  )
}

.parent_test_expect_same <- function(entries) {
  ids <- names(entries)
  expected <- .parent_equivalence_legacy(entries, ids)
  observed <- .parent_equivalence(entries, ids)
  testthat::expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE))
  testthat::expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
}

test_that("equivalence preserves non-transitive links and all output fields", {
  g1 <- c(0, 1, 2, NA_real_)
  g2 <- c(2, 1, 0, 0)
  g3 <- c(1, 1, 1, 1)
  g4 <- c(2, 2, NA_real_, 0)
  entries <- list(
    A = .parent_test_entry("S1", "D1", g1, g2),
    B = .parent_test_entry("S1", "D1", g3, g4),
    C = .parent_test_entry("SX", "DX", g3, g4),
    D = .parent_test_entry("SQ", "DQ", rep(0, 4), rep(1, 4)),
    E = .parent_test_entry("SE", "DE", g1, g2),
    F = .parent_test_entry("SF", "DF", g2, g1),
    G = .parent_test_entry("SG", "DG", c(0, NA_real_), g1),
    H = .parent_test_entry("SH", "DH", c(0, NaN), g2),
    I = .parent_test_entry("SI", "DI", c(0, -0), g1),
    J = .parent_test_entry("SJ", "DJ", c(0, 0), g1),
    K = .parent_test_entry(NA_character_, NA_character_, rep(NA_real_, 4), rep(NA_real_, 4)),
    L = .parent_test_entry(NA_character_, NA_character_, rep(NA_real_, 4), rep(NA_real_, 4)),
    M = .parent_test_entry(NA_character_, NA_character_, g1, g2),
    N = .parent_test_entry(NA_character_, NA_character_, g3, g4),
    O = .parent_test_entry("SO", "DO", g1, g2),
    P = .parent_test_entry("SP", "DP", c(g1, 1), g2),
    Q = .parent_test_entry("NA", "D1", g1, g2),
    R = .parent_test_entry(NA_character_, "D1", g3, g4),
    S = .parent_test_entry("NA", "D1", g1, g2)
  )
  .parent_test_expect_same(entries)
  .parent_test_expect_same(entries[c("A", "B", "C")])
  .parent_test_expect_same(entries["A"])
  .parent_test_expect_same(entries[character()])
})

test_that("equivalence keys preserve exact ID and genotype semantics", {
  set.seed(1621)
  genotype_values <- list(
    c(0, 1, 2, NA_real_),
    c(2, 1, 0, 0),
    c(1, 1, 1, 1),
    c(0, -0, NA_real_, NaN),
    c(0, 0, NA_real_, NA_real_),
    c(2, 2, NA_real_, 0),
    c(0, 0, 0, 0)
  )
  id_values <- c("S1", "S2", "D1", "D2", NA_character_, "NA", "")
  entries <- lapply(seq_len(80L), function(index) {
    sire_geno <- genotype_values[[sample.int(length(genotype_values), 1L)]]
    dam_geno <- genotype_values[[sample.int(length(genotype_values), 1L)]]
    if (index %% 11L == 0L) {
      sire_geno <- NULL
    }
    if (index %% 13L == 0L) {
      dam_geno <- NULL
    }
    if (index %% 17L == 0L) {
      sire_geno <- rep(NA_real_, 4L)
      dam_geno <- rep(NA_real_, 4L)
    }
    .parent_test_entry(
      sample(id_values, 1L), sample(id_values, 1L), sire_geno, dam_geno
    )
  })
  names(entries) <- sprintf("F%03d", seq_along(entries))
  .parent_test_expect_same(entries)
})

test_that("equivalence fingerprint collisions cannot join distinct parent pairs", {
  g1 <- c(0, 1, 2, NA_real_)
  g2 <- c(2, 1, 0, 0)
  g3 <- c(1, 1, 1, 1)
  entries <- list(
    A = .parent_test_entry("S1", "D1", g1, g2),
    B = .parent_test_entry("S2", "D2", g1, g2),
    C = .parent_test_entry("S3", "D3", g2, g1),
    D = .parent_test_entry("S4", "D4", g1, g3),
    E = .parent_test_entry("S5", "D5", g3, g2)
  )
  testthat::local_mocked_bindings(
    .parent_equivalence_geno_key = function(...) "collision",
    .package = test_pkg_name()
  )
  .parent_test_expect_same(entries)
})

test_that("forced collisions keep ID-then-genotype chains", {
  g1 <- c(0, 1, 2, NA_real_)
  g2 <- c(2, 1, 0, 0)
  g3 <- c(1, 1, 1, 1)
  g4 <- c(2, 2, NA_real_, 0)
  entries <- list(
    A = .parent_test_entry("S1", "D1", g1, g2),
    B = .parent_test_entry("S1", "D1", g3, g4),
    C = .parent_test_entry("SX", "DX", g3, g4)
  )
  testthat::local_mocked_bindings(
    .parent_equivalence_geno_key = function(...) "collision",
    .package = test_pkg_name()
  )
  .parent_test_expect_same(entries)
})

test_that("real NA and zero collisions keep ID-then-genotype chains", {
  g1 <- c(0, NA_real_, 1, 1)
  g2 <- c(NA_real_, 0, 1, 1)
  other <- c(2, 1, 0, 0)
  testthat::expect_identical(
    .parent_equivalence_geno_key(g1),
    .parent_equivalence_geno_key(g2)
  )
  entries <- list(
    A = .parent_test_entry("S1", "D1", g1, other),
    B = .parent_test_entry("S1", "D1", g2, other),
    C = .parent_test_entry("SX", "DX", g2, other)
  )
  .parent_test_expect_same(entries)
})

test_that("equivalence fingerprints are compact and preserve missing-value semantics", {
  testthat::expect_identical(
    .parent_equivalence_geno_key(c(0, -0, NA_real_, NaN)),
    .parent_equivalence_geno_key(c(-0, 0, NaN, NA_real_))
  )
  testthat::expect_false(identical(
    .parent_equivalence_geno_key(c(0, 1)),
    .parent_equivalence_geno_key(c(1, 0))
  ))
  testthat::expect_identical(.parent_equivalence_geno_key(NULL), NA_character_)
  key <- .parent_equivalence_geno_key(
    rep(c(0, 1, 2, NA_real_), length.out = 55000L)
  )
  testthat::expect_lte(nchar(key, type = "bytes"), 160L)
})
