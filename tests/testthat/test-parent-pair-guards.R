if (nzchar(Sys.getenv("R_COVR"))) {
  testthat::skip("Heavy stress suite; run in full under R CMD check")
}

# ============================================================================
# test-parent-pair-guards.R — parent-pair grid size guards (design §6.2)
#
# Two user-facing protections share one measurement of the grid the reference
# ref_check is about to compare:
#   * an internally built ref_check refuses an over-limit grid before comparing
#     anything, instead of truncating a bound the caller never set;
#   * a supplied ref_check that already truncated warns at the end of the call,
#     names the affected families, and says they cannot reach SUPPORTED.
# ============================================================================

.guard_registry <- function(n_pairs) {
  sire <- paste0("S", seq_len(n_pairs))
  dam <- paste0("D", seq_len(n_pairs))
  ids <- c(sire, dam, "T1")
  genotype <- matrix(
    0,
    nrow = length(ids),
    ncol = 8L,
    dimnames = list(ids, paste0("M", seq_len(8L)))
  )
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = paste0("F", seq_len(n_pairs)),
      sire_id = sire,
      dam_id = dam,
      stringsAsFactors = FALSE
    )
  )
}

.guard_genotype <- function(ids, n_markers = 8L) {
  matrix(
    0,
    nrow = length(ids),
    ncol = n_markers,
    dimnames = list(ids, paste0("M", seq_len(n_markers)))
  )
}

.guard_ref_sibs <- function(family_id, individual_id) {
  data.frame(
    individual_id = individual_id,
    family_id = family_id,
    weight = 1,
    stringsAsFactors = FALSE
  )
}

.legacy_parent_pair_key <- function(sire_id, dam_id) {
  encode <- function(id) {
    if (!.has_id(id)) {
      return("?")
    }
    id <- gsub("%", "%25", as.character(id), fixed = TRUE)
    utils::URLencode(id, reserved = TRUE)
  }
  pair <- c(encode(sire_id), encode(dam_id))
  paste(sort(pair, method = "radix"), collapse = ":")
}

# The role table every catalog in this file shares: the sire records first,
# then the dam records. Keeping the construction here means the grid tests
# cannot drift in column order or role spelling.
.guard_catalog <- function(sire_ids, dam_ids, genotype) {
  .build_candidate_parents(
    role_table = data.frame(
      parent_id = c(sire_ids, dam_ids),
      role = c(
        rep("SIRE", length(sire_ids)),
        rep("DAM", length(dam_ids))
      ),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
}

# The typed rows the zero-parent grid really builds, used to check the
# arithmetic demand without writing the same expansion in two tests.
.guard_typed_rows <- function(entries) {
  pools <- .parent_search_pools(entries)
  grid <- .zero_p_candidate_grid(pools$sire, pools$dam, 1e9)
  sum(!is.na(grid$table$sire_id) & !is.na(grid$table$dam_id))
}

# The simulated fixtures differ in family count, SNP count, reference-sibling
# count and seed; every caller uses the same offspring/missingness/error settings.
.guard_sim <- function(n_families, n_snps, n_ref_sibs_per_family, seed) {
  suppressMessages(simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = n_ref_sibs_per_family,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = seed
  ))
}

# The number of rows `.parent_candidates()` really builds for one family.
# The completion switch is explicit so the guard's completion-on measurement
# can be compared with both forms.
.guard_measured <- function(family_id, entries, catalog = NULL,
                            completion = TRUE) {
  pools <- .parent_search_pools(entries, catalog)
  nrow(.parent_candidates(
    entries[[family_id]],
    pools$sire,
    pools$dam,
    max_parent_pairs = 1e9,
    completion_search = completion
  )$table)
}

.guard_warnings <- function(expr) {
  collected <- list()
  value <- withCallingHandlers(
    force(expr),
    warning = function(w) {
      collected[[length(collected) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = collected)
}

test_that("the guard measures the two-parent typed grid", {
  registry <- .guard_registry(4L)
  entries <- .normalize_parents(registry$parents, registry$genotype)
  pair <- .parent_pair_grid_demand(entries, genotype = registry$genotype)

  expect_true(pair$applicable)
  expect_identical(pair$shape, "pair")
  expect_identical(pair$pair_source, "two")
  expect_equal(pair$pair_demand, 16) # 4 sires x 4 dams, no shared ID
  expect_equal(pair$overlap, 0L)
  expect_equal(pair$n_two, 4L)
  expect_equal(.guard_measured("F1", entries), 16L)
})

test_that("same-ID sire/dam pairs are not counted", {
  genotype <- .guard_genotype(c("A", "B", "C", "A1", "A2", "T1"))
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F0"),
    sire_id = c("A", "B", NA, NA),
    dam_id = c("C", NA, "B", NA),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  ref_sibs <- .guard_ref_sibs("F0", c("A1", "A2"))
  demand <- .parent_pair_grid_demand(entries, NULL, ref_sibs, genotype)

  # B is a sire in F2 and a dam in F3, so the typed grid drops (B, B).
  expect_equal(demand$sire_pool, 2L)
  expect_equal(demand$dam_pool, 2L)
  expect_equal(demand$overlap, 1L)
  expect_equal(demand$pair_demand, 3)
  # F2 and F3 carry no reference sibling of their own, so their completion search stays
  # closed and each compares its recorded side alone (2 rows), not S + D.
  expect_equal(demand$single_demand, 2)
  expect_false(demand$single_completion)
  expect_identical(demand$shape, "pair")
  expect_equal(.guard_measured("F1", entries), 3L)
  expect_equal(.guard_measured("F2", entries, completion = FALSE), 2L)
  expect_equal(.guard_measured("F3", entries, completion = FALSE), 2L)

  # The zero-parent typed grid drops the same pair.
  expect_equal(demand$pair_demand, .guard_typed_rows(entries))

  condition <- tryCatch(
    .check_parent_pair_grid(entries, NULL, 2L, ref_sibs, genotype),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(
    conditionMessage(condition),
    "sire pool 2 x dam pool 2 less 1 same-ID pairs",
    fixed = TRUE
  )
})

test_that("a one-parent table that loses a same-ID row is reported exactly", {
  genotype <- .guard_genotype(c("A", "B", "T1"))
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("A", "B", NA, NA),
    dam_id = c(NA, NA, "A", "B"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  demand <- .parent_pair_grid_demand(entries, NULL, NULL, genotype)

  expect_identical(demand$shape, "single")
  expect_equal(demand$sire_pool, 2L)
  expect_equal(demand$dam_pool, 2L)
  expect_equal(demand$single_same_id, 1L)
  expect_equal(demand$single_demand, 3) # 2 + 2 - 1
  expect_equal(.guard_measured("F1", entries), 3L)
  expect_equal(.guard_measured("F3", entries), 3L)

  condition <- tryCatch(
    .check_parent_pair_grid(entries, NULL, 2L, NULL, genotype),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(
    conditionMessage(condition),
    "sire pool 2 + dam pool 2 less 1 same-ID row",
    fixed = TRUE
  )
})

test_that("a one-parent family counts both sides and the recorded row", {
  genotype <- .guard_genotype(c("S1", "S2", "D1", "D2", "T1"))
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("S1", "S2", NA, NA),
    dam_id = c(NA, NA, "D1", "D2"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  demand <- .parent_pair_grid_demand(entries, genotype = genotype)

  expect_identical(demand$shape, "single")
  expect_equal(demand$sire_pool, 2L)
  expect_equal(demand$dam_pool, 2L)
  expect_equal(demand$single_demand, 4) # S + D, the recorded row only replaces
  expect_equal(demand$pair_demand, 0)
  expect_equal(demand$n_one, 4L)

  measured <- vapply(
    names(entries), .guard_measured,
    integer(1), entries = entries, completion = TRUE
  )
  measured_off <- vapply(
    names(entries), .guard_measured,
    integer(1), entries = entries, completion = FALSE
  )
  # With completion search open the table is exactly S + D; closing it can
  # only shrink the table, so the guard's measurement is the larger form.
  expect_equal(max(measured), demand$demand)
  expect_true(all(measured_off < demand$demand))
  expect_silent(.check_parent_pair_grid(entries, NULL, 4L, NULL, genotype))
  expect_error(
    .check_parent_pair_grid(entries, NULL, 3L, NULL, genotype),
    class = "sibswift_parent_pairs_exceeded"
  )
})

test_that("a one-parent family follows its own completion switch", {
  # The ref_check opens completion search only at two or more effective reference siblings.
  # Below that the family compares its recorded side alone, so the guard counts
  # the rows `.parent_candidates()` builds with completion off.
  genotype <- .guard_genotype(
    c("S1", "S2", "D1", "D2", "D3", "A1", "A2", "A3", "T1")
  )
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4", "F5"),
    sire_id = c("S1", NA, "S2", NA, NA),
    dam_id = c(NA, "D1", NA, "D2", "D3"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  one_each <- rbind(
    .guard_ref_sibs("F1", "A1"),
    .guard_ref_sibs("F2", "A2")
  )

  # One reference sibling each: completion closed, the recorded side alone. The sire pool
  # holds 2 and the dam pool 3, so the dam-side family decides.
  closed <- .parent_pair_grid_demand(
    entries, NULL, one_each, genotype, min_effective_markers = 1L
  )
  expect_identical(closed$shape, "single")
  expect_equal(closed$single_demand, 3)
  expect_false(closed$single_completion)
  expect_identical(closed$single_side, "dam")
  expect_equal(.guard_measured("F1", entries, completion = FALSE), 2L)
  expect_equal(.guard_measured("F2", entries, completion = FALSE), 3L)

  condition <- tryCatch(
    .check_parent_pair_grid(
      entries, NULL, 2L, one_each, genotype, min_effective_markers = 1L
    ),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, "compares 3 rows: dam pool 3 only", fixed = TRUE)
  expect_match(message, "fewer than two effective reference siblings", fixed = TRUE)
  expect_false(grepl("+ dam pool", message, fixed = TRUE))

  # A second reference sibling on F1 opens its completion search: the recorded row now
  # replaces a ledger row, and the family compares S + D.
  two_on_f1 <- rbind(one_each, .guard_ref_sibs("F1", "A3"))
  opened <- .parent_pair_grid_demand(
    entries, NULL, two_on_f1, genotype, min_effective_markers = 1L
  )
  expect_equal(opened$single_demand, 5)
  expect_true(opened$single_completion)
  expect_equal(.guard_measured("F1", entries, completion = TRUE), 5L)
  expect_equal(.guard_measured("F1", entries, completion = FALSE), 2L)

  # A zero weight or too few observed markers leaves the second reference sibling
  # ineffective, and the switch stays closed.
  zero_weight <- two_on_f1
  zero_weight$weight[[3L]] <- 0
  expect_false(.parent_pair_grid_demand(
    entries, NULL, zero_weight, genotype, min_effective_markers = 1L
  )$single_completion)

  thin <- genotype
  thin["A3", ] <- NA
  expect_false(.parent_pair_grid_demand(
    entries, NULL, two_on_f1, thin, min_effective_markers = 1L
  )$single_completion)

  one_marker <- thin
  one_marker["A3", 1L] <- 0
  expect_true(.parent_pair_grid_demand(
    entries, NULL, two_on_f1, one_marker, min_effective_markers = 1L
  )$single_completion)
  expect_false(.parent_pair_grid_demand(
    entries, NULL, two_on_f1, one_marker, min_effective_markers = 2L
  )$single_completion)

  # The recorded parent also in the opposite pool: with completion closed the
  # recorded side alone has no opposite-side row to share an ID with, so the
  # same-ID correction does not apply; with it open the row is dropped.
  overlap_geno <- .guard_genotype(c("A", "B", "A1", "A2", "T1"))
  overlap_parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("A", "B", NA, NA),
    dam_id = c(NA, NA, "A", "B"),
    stringsAsFactors = FALSE
  )
  overlap_entries <- .normalize_parents(overlap_parents, overlap_geno)
  overlap_ref_sibs <- rbind(
    .guard_ref_sibs("F1", "A1"),
    .guard_ref_sibs("F3", "A2")
  )
  overlap_demand <- .parent_pair_grid_demand(
    overlap_entries, NULL, overlap_ref_sibs, overlap_geno,
    min_effective_markers = 1L
  )
  expect_equal(overlap_demand$single_demand, 2)
  expect_equal(overlap_demand$single_same_id, 0L)
  expect_equal(.guard_measured("F1", overlap_entries, completion = FALSE), 2L)
  expect_equal(.guard_measured("F1", overlap_entries, completion = TRUE), 3L)
})

test_that("the guard's completion switch matches the reference check's own grid", {
  # End-to-end boundary: with a sire pool of 1 and a dam pool of 1, the reference check's
  # candidate table for the one-parent family is the recorded side alone (1
  # row) at one effective reference sibling, and S + D (2 rows) at two. The guard's demand
  # equals those table sizes, so a limit of 1 truncates only the open form.
  genotype <- .guard_genotype(c("S1", "D1", "A1", "A2", "T1"))
  parents <- data.frame(
    family_id = c("F1", "G1"),
    sire_id = c("S1", NA),
    dam_id = c(NA, "D1"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  one <- .guard_ref_sibs("F1", "A1")
  two <- .guard_ref_sibs("F1", c("A1", "A2"))

  closed <- .parent_pair_grid_demand(
    entries, NULL, one, genotype, min_effective_markers = 1L
  )
  expect_equal(closed$demand, 1)
  expect_false(closed$single_completion)
  check_closed <- suppressMessages(check_reference_records(
    genotype, parents, one,
    min_effective_markers = 1L, max_parent_pairs = closed$demand
  ))
  expect_false(any(check_closed$parents$candidate_truncated))

  opened <- .parent_pair_grid_demand(
    entries, NULL, two, genotype, min_effective_markers = 1L
  )
  expect_equal(opened$demand, 2)
  expect_true(opened$single_completion)
  check_short <- suppressMessages(check_reference_records(
    genotype, parents, two,
    min_effective_markers = 1L, max_parent_pairs = opened$demand - 1
  ))
  expect_true(check_short$parents$candidate_truncated[
    check_short$parents$family_id == "F1"
  ])
  check_opened <- suppressMessages(check_reference_records(
    genotype, parents, two,
    min_effective_markers = 1L, max_parent_pairs = opened$demand
  ))
  expect_false(any(check_opened$parents$candidate_truncated))
})

test_that("the effective-reference-sibling count follows the reference check's marker floor", {
  genotype <- .guard_genotype(c("S1", "A1", "A2", "T1"))
  entry <- .normalize_parents(
    list(F1 = list(family_id = "F1", sire_id = "S1")), genotype
  )$F1
  ref_sibs <- .guard_ref_sibs("F1", c("A1", "A2"))

  expect_equal(
    .effective_ref_sib_count("F1", entry, ref_sibs, genotype, 8L), 2L
  )
  expect_equal(
    .effective_ref_sib_count("F1", entry, ref_sibs, genotype, 9L), 0L
  )
  downgraded <- ref_sibs
  downgraded$weight[[1L]] <- 0
  expect_equal(
    .effective_ref_sib_count("F1", entry, downgraded, genotype, 1L), 1L
  )
  unobserved <- genotype
  unobserved["A2", ] <- NA
  expect_equal(
    .effective_ref_sib_count("F1", entry, ref_sibs, unobserved, 1L), 1L
  )

  # With no observed marker on the recorded parent the reference check counts
  # `n_effective = 0` per reference sibling, so a floor of zero still keeps both.
  no_parent <- .guard_genotype(c("X", "A1", "A2", "T1"))
  no_parent["X", ] <- NA
  absent <- .normalize_parents(
    list(G = list(family_id = "G", sire_id = "X")), no_parent
  )$G
  expect_null(absent$sire_geno)
  absent_ref_sibs <- .guard_ref_sibs("G", c("A1", "A2"))
  expect_equal(
    .effective_ref_sib_count("G", absent, absent_ref_sibs, no_parent, 0L),
    2L
  )
  expect_equal(
    .effective_ref_sib_count("G", absent, absent_ref_sibs, no_parent, 1L),
    0L
  )
})

test_that("an empty opposite pool leaves the one-parent row count", {
  genotype <- .guard_genotype(c(paste0("S", seq_len(5L)), "A1", "A2", "T1"))
  parents <- data.frame(
    family_id = c(paste0("F", seq_len(5L)), "F0"),
    sire_id = c(paste0("S", seq_len(5L)), NA),
    dam_id = NA_character_,
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  ref_sibs <- .guard_ref_sibs("F0", c("A1", "A2"))
  demand <- .parent_pair_grid_demand(entries, NULL, ref_sibs, genotype)

  expect_identical(demand$shape, "single")
  expect_equal(demand$sire_pool, 5L)
  expect_equal(demand$dam_pool, 0L)
  expect_equal(demand$single_demand, 5)
  expect_equal(demand$pair_demand, 0) # the zero-parent typed grid is empty
  expect_equal(demand$n_zero_search, 1L)
  expect_equal(.guard_measured("F1", entries), 5L)
})

test_that("mixed family types use the larger of the two shapes", {
  genotype <- .guard_genotype(c("S1", "D1", "D2", "D3", "T1"))
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("S1", "S1", NA, NA),
    dam_id = c("D1", NA, "D2", "D3"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  demand <- .parent_pair_grid_demand(entries, genotype = genotype)

  expect_true(demand$applicable)
  expect_equal(demand$n_two, 1L)
  expect_equal(demand$n_one, 3L)
  # The two-parent grid is 1 x 3 = 3; the one-parent grid is 1 + 3 = 4.
  expect_identical(demand$shape, "single")
  expect_equal(demand$demand, 4)
  expect_silent(.check_parent_pair_grid(entries, NULL, 4L, NULL, genotype))
  expect_error(
    .check_parent_pair_grid(entries, NULL, 3L, NULL, genotype),
    class = "sibswift_parent_pairs_exceeded"
  )
})

test_that("a zero-parent family is measured only when the reference check searches it", {
  genotype <- .guard_genotype(
    c(paste0("S", seq_len(3L)), paste0("D", seq_len(3L)), "A1", "A2", "T1")
  )
  parents <- data.frame(
    family_id = c(paste0("F", seq_len(3L)), paste0("G", seq_len(3L)), "F0"),
    sire_id = c(paste0("S", seq_len(3L)), rep(NA_character_, 3L), NA),
    dam_id = c(rep(NA_character_, 3L), paste0("D", seq_len(3L)), NA),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  ref_sibs <- .guard_ref_sibs("F0", c("A1", "A2"))

  # The pools come from the registered records; a catalog is not required.
  without_ref_sibs <- .parent_pair_grid_demand(entries, NULL, NULL, genotype)
  expect_equal(without_ref_sibs$n_zero_search, 0L)
  expect_equal(without_ref_sibs$pair_demand, 0)

  with_ref_sibs <- .parent_pair_grid_demand(entries, NULL, ref_sibs, genotype)
  expect_equal(with_ref_sibs$n_zero_search, 1L)
  expect_equal(with_ref_sibs$pair_demand, 9) # 3 x 3 typed pairs
  expect_identical(with_ref_sibs$shape, "pair")
  expect_identical(with_ref_sibs$pair_source, "zero")
  expect_equal(with_ref_sibs$demand, 9)

  expect_equal(with_ref_sibs$pair_demand, .guard_typed_rows(entries))
  expect_silent(
    .check_parent_pair_grid(entries, NULL, 9L, ref_sibs, genotype)
  )
  expect_error(
    .check_parent_pair_grid(entries, NULL, 8L, ref_sibs, genotype),
    class = "sibswift_parent_pairs_exceeded"
  )

  one_ref_sib <- .parent_pair_grid_demand(
    entries, NULL, .guard_ref_sibs("F0", "A1"), genotype
  )
  expect_equal(one_ref_sib$n_zero_search, 0L)

  unobserved <- genotype
  unobserved["A2", ] <- NA
  expect_equal(
    .parent_pair_grid_demand(
      entries, NULL, ref_sibs, unobserved
    )$n_zero_search,
    0L
  )

  # With no registered pools and no catalog there is nothing to search.
  zero_only <- entries[c("F0")]
  expect_false(
    .parent_pair_grid_demand(zero_only, NULL, ref_sibs, genotype)$applicable
  )
})

test_that("a zero-parent family with a catalog is measured without reference siblings", {
  genotype <- .guard_genotype(c("S1", "S2", "D1", "D2", "D3", "A1", "A2", "T1"))
  parents <- data.frame(
    family_id = "F0",
    sire_id = NA_character_,
    dam_id = NA_character_,
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  catalog <- .guard_catalog(
    c("S1", "S2"), c("D1", "D2", "D3"), genotype
  )
  ref_sibs <- .guard_ref_sibs("F0", c("A1", "A2"))

  expect_false(
    .parent_pair_grid_demand(entries, catalog, NULL, genotype)$applicable
  )
  with_catalog <- .parent_pair_grid_demand(entries, catalog, ref_sibs, genotype)
  expect_true(with_catalog$applicable)
  expect_identical(with_catalog$shape, "pair")
  expect_identical(with_catalog$pair_source, "zero")
  expect_equal(with_catalog$pair_demand, 6) # 2 sires x 3 dams
})

test_that("the guard passes a grid equal to the limit and refuses one more", {
  registry <- .guard_registry(100L)
  entries <- .normalize_parents(registry$parents, registry$genotype)

  at_limit <- .check_parent_pair_grid(entries, NULL, 10000L)
  expect_equal(at_limit$demand, 10000)
  expect_error(
    .check_parent_pair_grid(entries, NULL, 9999L),
    class = "sibswift_parent_pairs_exceeded"
  )
})

test_that("a one-parent roster also stops at the limit", {
  # The 1 x 9,999 pools come from a candidate catalog, so the boundary is
  # tested with two families. A family whose raw source rows are one above
  # the limit is enumerated by the real key; keeping nine thousand such
  # families in the roster would only repeat that walk.
  ids <- c("S1", paste0("D", seq_len(9999L)))
  genotype <- .guard_genotype(ids)
  catalog <- .guard_catalog(
    "S1", paste0("D", seq_len(9999L)), genotype
  )
  parents <- data.frame(
    family_id = c("F1", "G1"),
    sire_id = c("S1", NA_character_),
    dam_id = c(NA_character_, "D2"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)

  at_limit <- .check_parent_pair_grid(entries, catalog, 10000L, NULL, genotype)
  expect_identical(at_limit$shape, "single")
  expect_equal(at_limit$sire_pool, 1L)
  expect_equal(at_limit$dam_pool, 9999L)
  expect_equal(at_limit$demand, 10000)
  condition <- tryCatch(
    .check_parent_pair_grid(entries, catalog, 9999L, NULL, genotype),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(conditionMessage(condition), "10000", fixed = TRUE)
  expect_match(conditionMessage(condition), "9999", fixed = TRUE)
  expect_match(conditionMessage(condition), "sire pool 1 + dam pool 9999", fixed = TRUE)
})

test_that("the typed product does not cover a one-parent roster", {
  # One sire, 10,000 dams: a two-parent family compares 10,000 typed pairs,
  # but each one-parent family compares 10,001 rows. The pools come from the
  # candidate catalog, so one family of each shape carries the same boundary.
  ids <- c("S1", paste0("D", seq_len(10000L)))
  genotype <- .guard_genotype(ids, n_markers = 2L)
  catalog <- .guard_catalog(
    "S1", paste0("D", seq_len(10000L)), genotype
  )
  parents <- data.frame(
    family_id = c("F1", "G1"),
    sire_id = c("S1", NA_character_),
    dam_id = c("D1", "D1"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  demand <- .parent_pair_grid_demand(entries, catalog, NULL, genotype)

  expect_equal(demand$n_two, 1L)
  expect_equal(demand$pair_demand, 10000)
  expect_equal(demand$single_demand, 10001)
  expect_identical(demand$shape, "single")
  expect_equal(demand$demand, 10001)
  expect_error(
    .check_parent_pair_grid(entries, catalog, 10000L, NULL, genotype),
    class = "sibswift_parent_pairs_exceeded"
  )
  expect_silent(
    .check_parent_pair_grid(entries, catalog, 10001L, NULL, genotype)
  )
})

test_that("all-NA parents change the recorded family shape and guard demand", {
  genotype <- .guard_genotype(c("S1", "S2", "D1", "D2", "U", "V", "T1"))
  genotype[c("U", "V"), ] <- NA
  parents <- list(
    F1 = list(family_id = "F1", sire_id = "S1", dam_id = "D1"),
    F2 = list(family_id = "F2", sire_id = "S2", dam_id = "D2"),
    F3 = list(family_id = "F3", sire_id = "U", dam_id = "D1"),
    F4 = list(family_id = "F4", sire_id = "S1", dam_id = "V")
  )
  entries <- .normalize_parents(parents, genotype)
  expect_null(entries$F3$sire_geno)
  expect_null(entries$F4$dam_geno)

  demand <- .parent_pair_grid_demand(entries, NULL, NULL, genotype)
  expect_identical(demand$shape, "single")
  expect_equal(demand$pair_demand, 4)
  expect_equal(demand$single_demand, 5)
  expect_false(demand$pair_recorded_outside)
  expect_true(demand$single_recorded_outside)
  expect_equal(.guard_measured("F1", entries), 4L)
  expect_equal(.guard_measured("F3", entries), 5L)
  expect_equal(.guard_measured("F4", entries), 5L)

  expect_silent(.check_parent_pair_grid(entries, NULL, 5L, NULL, genotype))
  condition <- tryCatch(
    .check_parent_pair_grid(entries, NULL, 4L, NULL, genotype),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(
    conditionMessage(condition),
    "one-parent family compares 5 rows",
    fixed = TRUE
  )
})

test_that("all-NA only records become zero-parent families in the guard", {
  genotype <- .guard_genotype(c("A", "B", "X", "T1"))
  genotype["X", ] <- NA
  parents <- list(
    G1 = list(family_id = "G1", sire_id = "A"),
    G2 = list(family_id = "G2", sire_id = "X"),
    G3 = list(family_id = "G3", dam_id = "X"),
    G4 = list(family_id = "G4", dam_id = "B")
  )
  entries <- .normalize_parents(parents, genotype)
  expect_null(entries$G2$sire_geno)
  expect_null(entries$G3$dam_geno)

  demand <- .parent_pair_grid_demand(entries, NULL, NULL, genotype)
  expect_identical(demand$shape, "single")
  expect_equal(demand$n_one, 2L)
  expect_equal(demand$n_zero, 2L)
  expect_equal(demand$single_demand, 2)
  expect_false(demand$single_recorded_outside)
  expect_equal(.guard_measured("G1", entries), 2L)
  expect_equal(.guard_measured("G2", entries), 2L)
  expect_equal(.guard_measured("G3", entries), 2L)

  expect_silent(.check_parent_pair_grid(entries, NULL, 2L, NULL, genotype))
  condition <- tryCatch(
    .check_parent_pair_grid(entries, NULL, 1L, NULL, genotype),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(
    conditionMessage(condition),
    "one-parent family compares 2 rows",
    fixed = TRUE
  )
})

test_that("an all-NA catalog row does not enter the search pool", {
  genotype <- .guard_genotype(c("S1", "S2", "U", "D1", "D2", "T1"))
  genotype["U", ] <- NA
  parents <- list(
    F3 = list(family_id = "F3", sire_id = "U", dam_id = "D1")
  )
  entries <- .normalize_parents(parents, genotype)
  expect_null(entries$F3$sire_geno)
  catalog <- .guard_catalog(
    c("S1", "S2", "U"), c("D1", "D2"), genotype
  )

  demand <- .parent_pair_grid_demand(entries, catalog, NULL, genotype)
  expect_equal(demand$sire_pool, 2L)
  expect_equal(demand$dam_pool, 2L)
  expect_equal(demand$pair_demand, 0)
  expect_equal(demand$single_demand, 5)
  expect_false(demand$pair_recorded_outside)
  expect_equal(.guard_measured("F3", entries, catalog), 5L)
})

test_that("data-frame and list inputs normalize all-NA parents identically", {
  genotype <- .guard_genotype(c("S1", "S2", "D1", "D2", "U", "T1"))
  genotype["U", ] <- NA
  parents <- data.frame(
    family_id = c("F1", "F2", "F3"),
    sire_id = c("S1", "S2", "U"),
    dam_id = c("D1", "D2", "D1"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(parents, genotype)
  expect_null(entries$F3$sire_geno)
  demand <- .parent_pair_grid_demand(entries, NULL, NULL, genotype)

  list_entries <- .normalize_parents(list(
    F1 = list(family_id = "F1", sire_id = "S1", dam_id = "D1"),
    F2 = list(family_id = "F2", sire_id = "S2", dam_id = "D2"),
    F3 = list(family_id = "F3", sire_id = "U", dam_id = "D1")
  ), genotype)
  list_demand <- .parent_pair_grid_demand(list_entries, NULL, NULL, genotype)
  expect_identical(demand, list_demand)
  expect_equal(demand$sire_pool, 2L)
  expect_equal(demand$pair_demand, 4)
  expect_equal(demand$single_demand, 5)
  expect_equal(.guard_measured("F3", entries), 5L)
})

test_that("an internally built over-limit grid is refused before comparing", {
  registry <- .guard_registry(101L)
  condition <- tryCatch(
    assign_families(registry$genotype, registry$parents, test_ids = "T1", backend = "R",
    control = list(min_effective_markers = 1L)),
    error = function(e) e
  )

  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, "10201", fixed = TRUE)
  expect_match(message, "10000", fixed = TRUE)
  expect_match(message, "check_reference_records", fixed = TRUE)
  expect_match(message, "reference_check", fixed = TRUE)
  expect_false(grepl("No supported route", message, fixed = TRUE))
})

test_that("a short reference-sibling count keeps the reported demand on the recorded side", {
  # The review case at the default limit: a catalog of 10,001 sires and 100
  # dams around one registered one-parent family. With a single effective
  # reference sibling the reference check keeps completion search closed and
  # compares the recorded side alone, so the demand is 10,001, not 10,001 + 100.
  sire <- paste0("S", seq_len(10001L))
  dam <- paste0("D", seq_len(100L))
  genotype <- .guard_genotype(c(sire, dam, "A1", "A2", "T1"), n_markers = 2L)
  catalog <- .guard_catalog(sire, dam, genotype)
  parents <- list(F1 = list(family_id = "F1", sire_id = "S1"))

  condition <- tryCatch(
    assign_families(genotype, parents, .guard_ref_sibs("F1", "A1"), test_ids = "T1",
    candidate_parents = catalog, backend = "R", control = list(
      min_effective_markers = 1L)),
    error = function(e) e
  )

  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, "compares 10001 rows", fixed = TRUE)
  expect_match(message, "sire pool 10001 only", fixed = TRUE)
  expect_match(message, "fewer than two effective reference siblings", fixed = TRUE)
  expect_false(grepl("10101", message, fixed = TRUE))

  # A second effective reference sibling opens completion search: the same roster now
  # compares S + D and is refused at 10,101.
  opened <- tryCatch(
    assign_families(genotype, parents, .guard_ref_sibs("F1", c("A1", "A2")),
    test_ids = "T1", candidate_parents = catalog, backend = "R", control = list(
      min_effective_markers = 1L)),
    error = function(e) e
  )
  expect_s3_class(opened, "sibswift_parent_pairs_exceeded")
  expect_match(
    conditionMessage(opened),
    "compares 10101 rows: sire pool 10001 + dam pool 100",
    fixed = TRUE
  )
})

test_that("a mixed one-parent and zero-parent roster is refused before comparing", {
  # 202 one-parent families plus one zero-parent family with two reference siblings.
  # The one-parent rows total 202; the zero-parent typed grid is 101 x 101.
  n <- 101L
  sire <- paste0("S", seq_len(n))
  dam <- paste0("D", seq_len(n))
  genotype <- .guard_genotype(c(sire, dam, "A1", "A2", "T1"))
  parents <- data.frame(
    family_id = c(paste0("F", seq_len(2L * n)), "F0"),
    sire_id = c(sire, rep(NA_character_, n), NA),
    dam_id = c(rep(NA_character_, n), dam, NA),
    stringsAsFactors = FALSE
  )
  ref_sibs <- .guard_ref_sibs("F0", c("A1", "A2"))

  condition <- tryCatch(
    assign_families(genotype, parents, ref_sibs, test_ids = "T1", backend = "R",
      control = list(min_effective_markers = 1L)),
    error = function(e) e
  )

  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, "10201", fixed = TRUE)
  expect_match(message, "10000", fixed = TRUE)
  expect_match(message, "zero-parent", fixed = TRUE)
})

test_that("a reference-sibling-only family with a catalog is refused before comparing", {
  n <- 101L
  genotype <- .guard_genotype(
    c(paste0("S", seq_len(n)), paste0("D", seq_len(n)), "A1", "A2", "T1")
  )
  catalog <- .guard_catalog(
    paste0("S", seq_len(n)), paste0("D", seq_len(n)), genotype
  )
  ref_sibs <- .guard_ref_sibs("F0", c("A1", "A2"))

  condition <- tryCatch(
    assign_families(genotype, parents = NULL, ref_sibs = ref_sibs, test_ids = "T1",
      candidate_parents = catalog, backend = "R", control = list(
        min_effective_markers = 1L)),
    error = function(e) e
  )

  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, "10201", fixed = TRUE)
  expect_match(message, "zero-parent", fixed = TRUE)
  # A catalog call now has a supported larger-grid route: the reference check must be
  # rebuilt with the same catalog, and both are passed to `assign_families()`.
  expect_match(
    message,
    "candidate_parents = catalog, max_parent_pairs = 10201",
    fixed = TRUE
  )
  expect_match(message, "reference_check = ref_check", fixed = TRUE)
  expect_false(grepl("No supported route", message, fixed = TRUE))
})

test_that("an all-NA sire does not add a two-parent row at the default limit", {
  n <- 100L
  sire <- paste0("S", seq_len(n))
  dam <- paste0("D", seq_len(n))
  genotype <- .guard_genotype(c(sire, dam, "U", "A1", "A2", "T1"))
  genotype["U", ] <- NA
  parents <- lapply(seq_len(n), function(index) {
    list(
      family_id = paste0("F", index),
      sire_id = sire[[index]],
      dam_id = dam[[index]]
    )
  })
  names(parents) <- paste0("F", seq_len(n))
  parents$FOBS <- list(family_id = "FOBS", sire_id = "U", dam_id = "D1")
  entries <- .normalize_parents(parents, genotype)
  ref_sibs <- .guard_ref_sibs("FOBS", c("A1", "A2"))

  demand <- .parent_pair_grid_demand(entries, NULL, ref_sibs, genotype)
  expect_equal(demand$n_two, 100L)
  expect_equal(demand$n_one, 1L)
  expect_equal(demand$pair_demand, 10000)
  expect_equal(demand$single_demand, 101)
  expect_equal(demand$demand, 10000)
  expect_false(demand$pair_recorded_outside)
  expect_silent(.check_parent_pair_grid(entries, NULL, 10000L, ref_sibs, genotype))
  expect_error(
    .check_parent_pair_grid(entries, NULL, 9999L, ref_sibs, genotype),
    class = "sibswift_parent_pairs_exceeded"
  )
})

test_that("an all-NA catalog parent does not inflate the typed grid", {
  n <- 100L
  sire <- paste0("S", seq_len(n))
  dam <- paste0("D", seq_len(n))
  genotype <- .guard_genotype(c(sire, dam, "U", "T1"))
  genotype["U", ] <- NA
  catalog <- .guard_catalog(sire, dam, genotype)
  parents <- list(
    FOBS = list(family_id = "FOBS", sire_id = "U", dam_id = "D1")
  )
  entries <- .normalize_parents(parents, genotype)

  demand <- .parent_pair_grid_demand(entries, catalog, NULL, genotype)
  expect_equal(demand$n_two, 0L)
  expect_equal(demand$n_one, 1L)
  expect_equal(demand$pair_demand, 0)
  expect_equal(demand$single_demand, 201)
  expect_equal(demand$demand, 201)
  expect_equal(.guard_measured("FOBS", entries, catalog), 201L)
  expect_silent(.check_parent_pair_grid(entries, catalog, 201L, NULL, genotype))
  expect_error(
    .check_parent_pair_grid(entries, catalog, 200L, NULL, genotype),
    class = "sibswift_parent_pairs_exceeded"
  )
})

test_that("one- and zero-parent rosters without a catalog do not truncate", {
  sim <- .guard_sim(2, 100, 2, 4242)
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  check <- function(parents, rows = NULL) {
    captured <- .guard_warnings(suppressMessages(assign_families(
      sim$genotype, parents, sim$ref_sibs, test_ids = test_ids,
      backend = "R", control = list(min_effective_markers = 20)
    )))
    expect_s3_class(captured$value, "sibswift_result")
    if (!is.null(rows)) {
      expect_equal(nrow(captured$value$assignment), rows)
    }
    truncation <- Filter(
      function(w) inherits(w, "sibswift_parent_pairs_truncated"),
      captured$warnings
    )
    expect_length(truncation, 0L)
  }

  # One recorded parent per family: the one-parent roster still runs.
  parents_1p <- sim$parents
  parents_1p$dam_id <- NA_character_
  check(parents_1p, length(test_ids))

  # No recorded parent and no catalog: the guard is not applicable.
  parents_0p <- sim$parents
  parents_0p$sire_id <- NA_character_
  parents_0p$dam_id <- NA_character_
  check(parents_0p)
})

test_that("the end-of-call warning also covers a truncated zero-parent search", {
  ref_check <- structure(
    list(
      parents = data.frame(
        family_id = "F1",
        candidate_truncated = FALSE,
        stringsAsFactors = FALSE
      ),
      provisional_parent_pairs = data.frame(
        family_id = "F0",
        candidate_truncated = TRUE,
        stringsAsFactors = FALSE
      ),
      params = list(max_parent_pairs = 2L)
    ),
    class = "sibswift_reference_check"
  )
  captured <- .guard_warnings(.warn_truncated_grid(ref_check))

  expect_true(captured$value)
  truncation <- Filter(
    function(w) inherits(w, "sibswift_parent_pairs_truncated"),
    captured$warnings
  )
  expect_length(truncation, 1L)
  message <- conditionMessage(truncation[[1L]])
  expect_match(message, "F0", fixed = TRUE)
  expect_false(grepl("F1", message, fixed = TRUE))
  expect_match(message, "provisional", fixed = TRUE)
})

test_that("a supplied truncated ref_check names families and keeps brace IDs literal", {
  sim <- .guard_sim(3, 200, 1, 8107)
  ref_check <- suppressMessages(check_reference_records(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 20,
    max_parent_pairs = 2L
  ))
  expect_true(all(ref_check$parents$candidate_truncated))
  expect_true(all(ref_check$parents$status == "AMBIGUOUS"))

  captured <- .guard_warnings(suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, reference_check = ref_check,
    backend = "R", control = list(min_effective_markers = 20)
  )))

  truncation <- Filter(
    function(w) inherits(w, "sibswift_parent_pairs_truncated"),
    captured$warnings
  )
  expect_length(truncation, 1L)
  message <- conditionMessage(truncation[[1L]])
  for (family_id in ref_check$parents$family_id) {
    expect_match(message, family_id, fixed = TRUE)
  }
  expect_match(message, "max_parent_pairs", fixed = TRUE)
  expect_match(message, "AMBIGUOUS", fixed = TRUE)
  expect_match(message, "SUPPORTED", fixed = TRUE)
  expect_match(message, "reference_check", fixed = TRUE)
  expect_false(any(captured$value$assignment$status == "ASSIGNED"))

  # The same truncated fixture with brace IDs: the warning must keep them
  # literal rather than reading them as cli markup.
  braced <- sim
  recorded <- braced$parents$family_id
  renamed <- c("F{valid1}", "F{valid2}", "F{valid3}")
  braced$ref_sibs$family_id <- renamed[match(
    braced$ref_sibs$family_id, recorded
  )]
  braced$parents$family_id <- renamed
  braced_check <- suppressMessages(check_reference_records(
    braced$genotype,
    braced$parents,
    braced$ref_sibs,
    min_effective_markers = 20,
    max_parent_pairs = 2L
  ))

  braced_captured <- .guard_warnings(suppressMessages(assign_families(
    braced$genotype, braced$parents, braced$ref_sibs,
    reference_check = braced_check,
    backend = "R", control = list(min_effective_markers = 20)
  )))

  expect_s3_class(braced_captured$value, "sibswift_result")
  braced_truncation <- Filter(
    function(w) inherits(w, "sibswift_parent_pairs_truncated"),
    braced_captured$warnings
  )
  expect_length(braced_truncation, 1L)
  braced_message <- conditionMessage(braced_truncation[[1L]])
  for (family_id in renamed) {
    expect_match(braced_message, family_id, fixed = TRUE)
  }
})

test_that("a catalog ref_check offers the larger-ref_check route with the same catalog", {
  ref_check <- structure(
    list(
      parents = data.frame(
        family_id = "F1",
        candidate_truncated = TRUE,
        stringsAsFactors = FALSE
      ),
      provisional_parent_pairs = data.frame(
        family_id = character(0),
        candidate_truncated = logical(0),
        stringsAsFactors = FALSE
      ),
      params = list(
        max_parent_pairs = 2L,
        candidate_parents_used = TRUE
      )
    ),
    class = "sibswift_reference_check"
  )
  captured <- .guard_warnings(.warn_truncated_grid(ref_check))
  truncation <- Filter(
    function(w) inherits(w, "sibswift_parent_pairs_truncated"),
    captured$warnings
  )
  expect_length(truncation, 1L)
  message <- conditionMessage(truncation[[1L]])
  expect_match(message, "candidate_parents", fixed = TRUE)
  expect_match(message, "build the reference check with a larger limit", fixed = TRUE)
  expect_match(message, "same catalog", fixed = TRUE)
  expect_false(grepl("No supported route", message, fixed = TRUE))
})

test_that("a pair that appears under both roles collapses to one row", {
  # A roster can put the same two ids in both pools: one family records (A, B)
  # and another records (B, A). The builder keys rows by the sorted pair, so
  # the two orientations are one row. The guard must count one, not two.
  genotype <- .guard_genotype(c("A", "B", "T1"))
  swapped <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("A", "B"),
    dam_id = c("B", "A"),
    stringsAsFactors = FALSE
  )
  entries <- .normalize_parents(swapped, genotype)
  demand <- .parent_pair_grid_demand(entries, genotype = genotype)

  expect_identical(demand$shape, "pair")
  expect_equal(demand$sire_pool, 2L)
  expect_equal(demand$dam_pool, 2L)
  expect_equal(demand$pair_same_id, 2L)
  expect_equal(demand$pair_merged, 1)
  expect_equal(demand$pair_demand, 1) # 2 x 2, less 2 same-ID rows, less 1 pair
  expect_false(demand$pair_recorded_outside)
  expect_equal(.guard_measured("F1", entries), 1L)
  expect_equal(.guard_measured("F2", entries), 1L)

  # The same swap on a wider roster: 4 x 4 less 4 same-ID rows, less the 6
  # pairs that each appear in both orientations.
  wide <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("A", "B", "C", "D"),
    dam_id = c("B", "A", "D", "C"),
    stringsAsFactors = FALSE
  )
  wide_genotype <- .guard_genotype(c("A", "B", "C", "D", "T1"))
  wide_entries <- .normalize_parents(wide, wide_genotype)
  wide_demand <- .parent_pair_grid_demand(
    wide_entries, genotype = wide_genotype
  )
  expect_equal(wide_demand$pair_same_id, 4L)
  expect_equal(wide_demand$pair_merged, 6)
  expect_equal(wide_demand$pair_demand, 6)
  expect_equal(.guard_measured("F1", wide_entries), 6L)

  expect_silent(.check_parent_pair_grid(wide_entries, NULL, 6L))
  condition <- tryCatch(
    .check_parent_pair_grid(wide_entries, NULL, 5L),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(
    conditionMessage(condition),
    paste0(
      "sire pool 4 x dam pool 4 less 4 same-ID pairs ",
      "less 6 pairs that share a pair key"
    ),
    fixed = TRUE
  )
})

test_that("the counter reads the recorded pair in either orientation", {
  # The public route cannot reach pools that hold the recorded pair only
  # reversed: a catalog role that conflicts with the recorded roles is refused
  # before the guard runs. The counter is exercised directly so that the exact
  # rule stays pinned: a recorded (A, B) against pools holding (B, A) is one
  # row, because the builder's key folds the two ordinary ids either way. The
  # fold is read from the key during enumeration -- there is no membership
  # test -- so the upper bound keeps both rows (`expanded + 1`), and only the
  # exact count may say one. The `en_US.UTF-8` counterpart in the subprocess
  # test shows the same construction with ids the locale ties, where the
  # reverse row is a second row and the bound stays above the count.
  genotype <- .guard_genotype(c("A", "B", "T1"))
  entry <- .normalize_parents(
    list(F1 = list(family_id = "F1", sire_id = "A", dam_id = "B")),
    genotype
  )$F1
  sire_pool <- list(B = genotype["B", ])
  dam_pool <- list(A = genotype["A", ])
  plan <- .parent_candidate_plan(entry, sire_pool, dam_pool, TRUE)

  count <- .parent_candidate_count(plan)
  expect_equal(count$size, 1)
  expect_identical(count$bound, "exact")
  expect_false(count$recorded_outside)
  expect_equal(count$upper, 2)
  expect_equal(nrow(.build_parent_candidates(plan)), 1L)
})

test_that("the row count agrees with the built table across the shapes", {
  # Each case below needed its own correction in an earlier version. There is
  # one counting mechanism now -- every source row is keyed by the builder's
  # own key function -- so the count must equal the generator's table and the
  # enumerated key set must be exactly the table's rows without the recorded
  # row when the recorded row was already present.
  check_shape <- function(name, entry, sire_pool, dam_pool, completion,
                          expected) {
    plan <- .parent_candidate_plan(
      entry, sire_pool, dam_pool, completion
    )
    count <- .parent_candidate_count(plan)
    expect_equal(count$size, expected, info = name)
    expect_identical(count$bound, "exact", info = name)
    expect_equal(
      nrow(.parent_candidates(
        entry, sire_pool, dam_pool, 1e9, completion
      )$table),
      expected,
      info = name
    )
    rowset <- .parent_candidate_rowset(plan)
    expect_true(rowset$exact, info = name)
    expect_false(rowset$bounded, info = name)
    # The admission and skip shortcuts read this number without computing a
    # key, so it must never sit below the real table.
    expect_true(
      rowset$upper >= nrow(.build_parent_candidates(plan)),
      info = name
    )
    expect_equal(
      rowset$distinct,
      nrow(.build_parent_candidates(plan)) - 1L +
        as.integer(rowset$recorded_inside),
      info = name
    )
    expect_equal(
      rowset$merged, rowset$typed - rowset$distinct,
      info = name
    )
  }

  # S + D - 1: one sire and one dam family each side, the recorded parent of
  # one family also sitting in the opposite pool.
  genotype <- .guard_genotype(c("A", "B", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("A", "B", NA, NA),
    dam_id = c(NA, NA, "A", "B"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  check_shape("s_plus_d_minus_one", entries$F1, pools$sire, pools$dam, TRUE, 3)

  # A recorded pair outside the pools: the list route turns an all-NA genotype
  # into `NULL`, so the recorded parent leaves the search pool.
  genotype <- .guard_genotype(c("S1", "S2", "D1", "D2", "U", "T1"))
  genotype["U", ] <- NA
  entries <- .normalize_parents(list(
    F1 = list(family_id = "F1", sire_id = "S1", dam_id = "D1"),
    F2 = list(family_id = "F2", sire_id = "S2", dam_id = "D2"),
    F3 = list(family_id = "F3", sire_id = "U", dam_id = "D1")
  ), genotype)
  pools <- .parent_search_pools(entries)
  check_shape("recorded_outside", entries$F3, pools$sire, pools$dam, TRUE, 5)

  # The completion switch: closed, the recorded side alone; open, both sides.
  genotype <- .guard_genotype(c("S1", "S2", "D1", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("G1", "G2", "G3"),
    sire_id = c("S1", "S2", NA),
    dam_id = c(NA, NA, "D1"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  check_shape("completion_closed", entries$G3, pools$sire, pools$dam, FALSE, 1)
  check_shape("completion_open", entries$G3, pools$sire, pools$dam, TRUE, 3)

  # Dual roles: every id is a sire in one family and a dam in another.
  genotype <- .guard_genotype(c("A", "B", "C", "D", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("A", "B", "C", "D"),
    dam_id = c("B", "A", "D", "C"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  check_shape("dual_role_merge", entries$F1, pools$sire, pools$dam, TRUE, 6)
})

test_that("the typed row count matches the expanded grid", {
  # `.typed_pair_rows()` is the arithmetic the zero-parent demand uses
  # in place of comparing a rectangle of over a hundred million rows. The
  # candidate-row count no longer uses it: every source row there is keyed
  # with the builder's own function. It is checked against the expansion
  # wherever the plan can feed it: pool names (no NA) and the missing-ID
  # sentinel on one whole side. The zero-parent grid keeps both orientations,
  # so the count is the rectangle less the same-ID rows and nothing else; it
  # makes no claim about which rows a pair key folds.
  cases <- list(
    list(sire = c("A", "B"), dam = c("C", "D")),
    list(sire = c("A", "B"), dam = c("B", "A")),
    list(sire = c("A", "B", "C"), dam = c("A", "B", "C")),
    list(sire = "A", dam = "A"),
    list(sire = c("A", "B"), dam = character(0)),
    list(sire = character(0), dam = "A"),
    list(sire = NA_character_, dam = c("A", "B")),
    list(sire = c("A", "B"), dam = NA_character_)
  )
  for (case in cases) {
    grid <- .typed_pair_grid(case$sire, case$dam)
    expect_equal(.typed_pair_rows(case$sire, case$dam), nrow(grid))
  }

  # The plan never mixes the sentinel with real ids on one side; a source that
  # does would break the arithmetic, so it is refused instead.
  expect_error(
    .parent_source_footprint(list(
      sire_ids = c(NA_character_, "A"),
      dam_ids = "B",
      excluded_same_id = 0L
    )),
    "mixes the missing-ID sentinel"
  )
})

test_that("pair keys keep distinct parent rows separate", {
  check_keys <- function(name, entry, sire_pool, dam_pool, completion,
                         expected, merged) {
    plan <- .parent_candidate_plan(
      entry, sire_pool, dam_pool, completion
    )
    count <- .parent_candidate_count(plan)
    expect_equal(count$size, expected, info = name)
    expect_equal(count$merged, merged, info = name)
    expect_equal(
      nrow(.parent_candidates(
        entry, sire_pool, dam_pool, 1e9, completion
      )$table),
      expected,
      info = name
    )
    rowset <- .parent_candidate_rowset(plan)
    expect_equal(
      rowset$typed - rowset$distinct, merged,
      info = name
    )
  }

  expect_identical(.parent_pair_key("A", "B"), "A:B")
  expect_identical(
    .parent_pair_key("A", "B:C"),
    .parent_pair_key("B:C", "A")
  )
  expect_false(identical(
    .parent_pair_key("A", "B:C"),
    .parent_pair_key("A:B", "C")
  ))
  expect_false(identical(
    .parent_pair_key("A:B", "C"),
    .parent_pair_key("A%3AB", "C")
  ))
  expect_false(identical(
    .parent_pair_key("A", NA),
    .parent_pair_key("A", "?")
  ))

  genotype <- .guard_genotype(c("A", "A:B", "B:C", "C", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("A", "A:B"),
    dam_id = c("B:C", "C"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  check_keys("colon_ids", entries$F1, pools$sire, pools$dam, TRUE, 4, 0)

  genotype <- .guard_genotype(c("A", "?", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("G1", "G2"),
    sire_id = c("A", NA),
    dam_id = c(NA, "?"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  check_keys("missing_and_literal_ids", entries$G1, pools$sire, pools$dam,
             TRUE, 2, 0)
})

test_that("vectorized pair keys reproduce the legacy scalar keys exactly", {
  ids <- c(
    "A", "B:C", "A:B", "A%3AB", "%", "?", "", "A B", "A/B",
    "a", NA_character_, "\u00e9", "e\u0301"
  )
  pairs <- expand.grid(
    sire = ids, dam = ids, stringsAsFactors = FALSE
  )
  expected <- mapply(
    .legacy_parent_pair_key, pairs$sire, pairs$dam, USE.NAMES = FALSE
  )
  expect_identical(.parent_pair_keys(pairs$sire, pairs$dam), expected)

  keep <- is.na(pairs$sire) | is.na(pairs$dam) | pairs$sire != pairs$dam
  expect_identical(.row_keys(pairs$sire, pairs$dam), expected[keep])
  expect_identical(.parent_pair_keys(character(), character()), character())
  expect_identical(.row_keys(rep("A", 3L), rep("A", 3L)), character())
})

test_that("vectorized pair keys encode each distinct ID once per call", {
  pairs <- expand.grid(
    sire = c("A", "A", "B", NA, "?"),
    dam = c("B", "A", "", NA, "?"),
    stringsAsFactors = FALSE
  )
  calls <- 0L
  real_encode <- .parent_id_key
  testthat::with_mocked_bindings(
    .parent_pair_keys(pairs$sire, pairs$dam),
    .parent_id_key = function(id) {
      calls <<- calls + 1L
      real_encode(id)
    },
    .package = test_pkg_name()
  )
  expect_identical(calls, length(unique(c(pairs$sire, pairs$dam))))
})

test_that("vectorized candidate keys preserve complete candidate tables", {
  scalar_build <- function(plan) {
    pieces <- lapply(plan$sources, function(source) {
      piece <- .typed_pair_grid(source$sire_ids, source$dam_ids)
      piece$completion <- rep(identical(source$kind, "completion"), nrow(piece))
      piece
    })
    grid <- do.call(rbind, pieces)
    grid$pair_key <- if (nrow(grid) == 0L) {
      character(0)
    } else {
      mapply(.legacy_parent_pair_key, grid$sire_id, grid$dam_id, USE.NAMES = FALSE)
    }
    recorded_row <- data.frame(
      sire_id = plan$recorded_sire_id,
      dam_id = plan$recorded_dam_id,
      completion = FALSE,
      pair_key = plan$recorded_key,
      stringsAsFactors = FALSE
    )
    grid <- rbind(
      recorded_row,
      grid[grid$pair_key != plan$recorded_key, , drop = FALSE]
    )
    grid[!duplicated(grid$pair_key), , drop = FALSE]
  }

  genotype <- .guard_genotype(c("A", "A:B", "B:C", "C", "?", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("F1", "F2", "F3", "F4", "F5"),
    sire_id = c("A", "A:B", NA, "A", NA),
    dam_id = c("B:C", "C", "?", NA, "B:C"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  for (entry in entries) {
    for (completion in c(TRUE, FALSE)) {
      plan <- .parent_candidate_plan(entry, pools$sire, pools$dam, completion)
      expect_identical(.build_parent_candidates(plan), scalar_build(plan))
    }
  }
})

test_that("vectorized keys preserve complete zero-parent candidate grids", {
  scalar_zero_grid <- function(sire_pool, dam_pool, max_parent_pairs) {
    typed <- .typed_pair_grid(names(sire_pool), names(dam_pool))
    truncated <- nrow(typed) > max_parent_pairs
    if (truncated) {
      typed <- typed[seq_len(max_parent_pairs), , drop = FALSE]
    }
    grid <- rbind(
      typed,
      data.frame(
        sire_id = names(sire_pool),
        dam_id = rep(NA_character_, length(sire_pool)),
        stringsAsFactors = FALSE
      ),
      data.frame(
        sire_id = rep(NA_character_, length(dam_pool)),
        dam_id = names(dam_pool),
        stringsAsFactors = FALSE
      ),
      data.frame(
        sire_id = NA_character_,
        dam_id = NA_character_,
        stringsAsFactors = FALSE
      )
    )
    grid$pair_key <- mapply(
      .legacy_parent_pair_key, grid$sire_id, grid$dam_id, USE.NAMES = FALSE
    )
    sire_genotypes <- lapply(grid$sire_id, function(parent_id) {
      if (.has_id(parent_id)) sire_pool[[parent_id]] else NULL
    })
    dam_genotypes <- lapply(grid$dam_id, function(parent_id) {
      if (.has_id(parent_id)) dam_pool[[parent_id]] else NULL
    })
    list(
      table = grid,
      sire_genotypes = sire_genotypes,
      dam_genotypes = dam_genotypes,
      truncated = truncated
    )
  }

  genotype <- .guard_genotype(c("A", "A:B", "B:C", "C", "?", "T1"))
  entries <- .normalize_parents(data.frame(
    family_id = c("F1", "F2", "F3", "F4", "F5"),
    sire_id = c("A", "A:B", NA, "A", NA),
    dam_id = c("B:C", "C", "?", NA, "B:C"),
    stringsAsFactors = FALSE
  ), genotype)
  pools <- .parent_search_pools(entries)
  for (limit in c(1e9, 6L, 5L)) {
    expect_identical(
      .zero_p_candidate_grid(pools$sire, pools$dam, limit),
      scalar_zero_grid(pools$sire, pools$dam, limit)
    )
  }
  expect_false(.zero_p_candidate_grid(pools$sire, pools$dam, 6L)$truncated)
  expect_true(.zero_p_candidate_grid(pools$sire, pools$dam, 5L)$truncated)
  expect_identical(
    .zero_p_candidate_grid(list(), list(), 1e9),
    scalar_zero_grid(list(), list(), 1e9)
  )
})

test_that("a real table exactly at the default limit is not refused", {
  # The 80 x 125 rectangle contains IDs with colons and still has exactly
  # 10,000 distinct rows. The recorded pair replaces its row instead of adding
  # one, so the public entry must reach the reference check at the default limit.
  sire <- c("A", "A:B", paste0("S", 3:80))
  dam <- c("B:C", "C", paste0("D", 3:125))
  genotype <- .guard_genotype(c(sire, dam, "A1", "A2", "T1"))
  parents <- lapply(seq_along(c(sire, dam)), function(index) {
    id <- c(sire, dam)[[index]]
    if (index <= length(sire)) {
      list(family_id = paste0("S", index), sire_id = id)
    } else {
      list(family_id = paste0("D", index), dam_id = id)
    }
  })
  names(parents) <- vapply(parents, `[[`, character(1), "family_id")
  parents$TARGET <- list(family_id = "TARGET", sire_id = "A", dam_id = "B:C")
  ref_sibs <- .guard_ref_sibs("TARGET", c("A1", "A2"))

  entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  pools <- .parent_search_pools(entries)
  demand <- .parent_pair_grid_demand(
    entries,
    ref_sib_table = ref_sib_table, genotype = genotype,
    min_effective_markers = 1L
  )
  expect_identical(demand$shape, "pair")
  expect_equal(demand$demand, 10000)
  expect_equal(demand$pair_merged, 0)
  expect_false(demand$pair_recorded_outside)
  expect_equal(
    nrow(.parent_candidates(
      entries$TARGET, pools$sire, pools$dam, 1e9, TRUE
    )$table),
    10000
  )

  # The public call builds its own ref_check; the reference check is replaced by a sentinel
  # so the test stops at the moment the preflight lets the call in. The mock
  # keeps `max_parent_pairs` because the preflight reads the default limit
  # from that formal, and the number is checked against the package's own
  # default before the mock is installed.
  real_limit <- .internal_pair_limit("strict", NULL)
  expect_identical(real_limit, 10000L)
  seen <- new.env(parent = emptyenv())
  seen$entered <- FALSE
  testthat::local_mocked_bindings(
    check_reference_records = function(..., max_parent_pairs = 10000L) {
      seen$entered <- TRUE
      seen$max_parent_pairs <- max_parent_pairs
      stop(structure(
        list(message = "REACHED_CHECK", call = NULL),
        class = c("guard_test_reached_check", "error", "condition")
      ))
    },
    .package = test_pkg_name()
  )
  condition <- tryCatch(
    suppressMessages(assign_families(genotype, parents, ref_sibs, test_ids = "T1", backend = "R",
                       control = list(min_effective_markers = 1L))),
    error = function(e) e
  )
  expect_s3_class(condition, "guard_test_reached_check")
  expect_true(seen$entered)
  expect_identical(seen$max_parent_pairs, real_limit)
})

test_that("sorted ids that tie under the locale agree with the built table", {
  # The precomposed and decomposed forms of "e with acute" can tie under
  # en_US.UTF-8 even when the whole input vector appears sorted. Exact row
  # counts verify that radix-ordered pair keys give the same result in both
  # locales. Child processes are required because collation is fixed at start.
  # R marks these escapes as UTF-8, so the C-locale control also has one order
  # for the two forms regardless of input order.
  original <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", original), add = TRUE)
  available <- suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))
  Sys.setlocale("LC_COLLATE", original)
  expect_identical(Sys.getlocale("LC_COLLATE"), original)
  skip_if_not(nzchar(available), "en_US.UTF-8 is not available")
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
  script <- tempfile(fileext = ".R")
  on.exit(unlink(script), add = TRUE)
  writeLines(c(
    "root <- Sys.getenv(\"AAPA_GUARD_ROOT\")",
    "if (nzchar(root) &&",
    "    file.exists(file.path(root, \"R\", \"reference_check.R\"))) {",
    "  suppressMessages(pkgload::load_all(root, quiet = TRUE))",
    "} else {",
    "  suppressPackageStartupMessages(library(sibswift))",
    "}",
    "f <- function(name) getFromNamespace(name, \"sibswift\")",
    "shared <- c(\"\\u00e9\", \"e\\u0301\", sprintf(\"f%03d\", 1:7))",
    "make_genotype <- function(ids) {",
    "  matrix(0, length(ids), 8L,",
    "    dimnames = list(ids, paste0(\"M\", 1:8)))",
    "}",
    "poolize <- function(x, genotype) {",
    "  stats::setNames(lapply(x, function(id) genotype[id, ]), x)",
    "}",
    "check <- function(prefix, sire, dam, limit) {",
    "  genotype <- make_genotype(unique(c(sire, dam)))",
    "  entry <- f(\".normalize_parents\")(list(TARGET = list(",
    "    family_id = \"TARGET\", sire_id = \"\\u00e9\",",
    "    dam_id = \"e\\u0301\"",
    "  )), genotype)$TARGET",
    "  plan <- f(\".parent_candidate_plan\")(entry,",
    "    poolize(sire, genotype), poolize(dam, genotype))",
    "  built <- nrow(f(\".build_parent_candidates\")(plan))",
    "  count <- f(\".parent_candidate_count\")(plan)",
    "  parents <- data.frame(",
    "    family_id = c(sprintf(\"FS%03d\", seq_along(sire)),",
    "      sprintf(\"FD%03d\", seq_along(dam)), \"Z_TARGET\"),",
    "    sire_id = c(sire, rep(NA_character_, length(dam)), \"\\u00e9\"),",
    "    dam_id = c(rep(NA_character_, length(sire)), dam, \"e\\u0301\"),",
    "    stringsAsFactors = FALSE",
    "  )",
    "  entries <- f(\".normalize_parents\")(parents, genotype)",
    "  # Without a limit the preflight counts every family exactly; that is the",
    "  # figure the built table and the counter are compared with.",
    "  demand <- f(\".parent_pair_grid_demand\")(entries, NULL, NULL,",
    "    genotype, 1L)",
    "  refused <- inherits(tryCatch(",
    "    f(\".check_parent_pair_grid\")(entries,",
    "      max_parent_pairs = limit, genotype = genotype),",
    "    error = identity), \"sibswift_parent_pairs_exceeded\")",
    "  values <- c(",
    "    collate = Sys.getlocale(\"LC_COLLATE\"),",
    "    sorteq = as.character(",
    "      identical(sort(shared), shared) &&",
    "        identical(sort(shared), sort(rev(shared)))),",
    "    built = as.character(built),",
    "    count = as.character(count$size),",
    "    bound = count$bound,",
    "    demand = as.character(demand$demand),",
    "    exact = as.character(demand$demand_exact),",
    "    refused = as.character(refused)",
    "  )",
    "  stats::setNames(values, paste0(prefix, \"_\", names(values)))",
    "}",
    "# A recorded pair that appears in the pools only reversed. The bound must",
    "# not subtract it: whether the builder folds it is decided by the key, and",
    "# under en_US.UTF-8 the two orientations of the tied ids key apart. The",
    "# two-family runs count a smaller family first (the larger one must still",
    "# be enumerated) and the larger first (the smaller may be skipped, but its",
    "# real table must not exceed the maximum already measured).",
    "check_reverse <- function(prefix, n) {",
    "  ids <- c(\"\\u00e9\", \"e\\u0301\")",
    "  sire <- c(ids[[2L]], if (n > 1L) paste0(\"zS\", seq_len(n - 1L)))",
    "  dam <- c(ids[[1L]], if (n > 1L) paste0(\"zD\", seq_len(n - 1L)))",
    "  genotype <- make_genotype(unique(c(sire, dam)))",
    "  make_parent <- function(family_id, sire_id, dam_id) {",
    "    entry <- list(",
    "      family_id = family_id, sire_id = sire_id, dam_id = dam_id",
    "    )",
    "    f(\".normalize_parents\")(stats::setNames(list(entry),",
    "      family_id), genotype)[[family_id]]",
    "  }",
    "  base_parent <- make_parent(\"BASE\", ids[[2L]], ids[[1L]])",
    "  target_parent <- make_parent(\"TARGET\", ids[[1L]], ids[[2L]])",
    "  sire_pool <- poolize(sire, genotype)",
    "  dam_pool <- poolize(dam, genotype)",
    "  base_plan <- f(\".parent_candidate_plan\")(base_parent,",
    "    sire_pool, dam_pool)",
    "  target_plan <- f(\".parent_candidate_plan\")(target_parent,",
    "    sire_pool, dam_pool)",
    "  actual <- c(",
    "    base = nrow(f(\".build_parent_candidates\")(base_plan)),",
    "    target = nrow(f(\".build_parent_candidates\")(target_plan))",
    "  )",
    "  base_count <- f(\".parent_candidate_count\")(base_plan)",
    "  counted <- f(\".parent_candidate_count\")(target_plan)",
    "  admitted <- f(\".parent_candidate_count\")(target_plan,",
    "    admit = n * n)",
    "  fwd <- f(\".pair_family_counts\")(",
    "    list(BASE = base_plan, TARGET = target_plan), c(2L, 2L), Inf, Inf)",
    "  bwd <- f(\".pair_family_counts\")(",
    "    list(TARGET = target_plan, BASE = base_plan), c(2L, 2L), Inf, Inf)",
    "  top <- function(x) {",
    "    f(\".largest_family_count\")(x$counts, c(2L, 2L), 2L)",
    "  }",
    "  skipped_safe <- function(x, actuals) {",
    "    bounds <- vapply(x$counts, function(count) {",
    "      if (is.null(count)) NA_character_ else count$bound",
    "    }, character(1))",
    "    skipped <- which(bounds == \"skipped\")",
    "    if (length(skipped) == 0L) return(TRUE)",
    "    all(actuals[skipped] <= top(x)$size)",
    "  }",
    "  fwd_top <- top(fwd)",
    "  bwd_top <- top(bwd)",
    "  values <- c(",
    "    base_actual = as.character(actual[[\"base\"]]),",
    "    target_actual = as.character(actual[[\"target\"]]),",
    "    upper = as.character(counted$upper),",
    "    upper_ok = as.character(",
    "      all(c(base_count$upper, counted$upper) >= actual)),",
    "    admit_bound = admitted$bound,",
    "    admit_size = as.character(admitted$size),",
    "    fwd_max = as.character(fwd_top$size),",
    "    fwd_bound = fwd_top$bound,",
    "    fwd_complete = as.character(fwd$complete),",
    "    fwd_true = as.character(max(actual)),",
    "    bwd_max = as.character(bwd_top$size),",
    "    bwd_bound = bwd_top$bound,",
    "    bwd_complete = as.character(bwd$complete),",
    "    bwd_base_bound = bwd$counts[[2L]]$bound,",
    "    skip_fwd_ok = as.character(skipped_safe(fwd,",
    "      actual[c(\"base\", \"target\")])),",
    "    skip_bwd_ok = as.character(skipped_safe(bwd,",
    "      actual[c(\"target\", \"base\")]))",
    "  )",
    "  stats::setNames(values, paste0(prefix, \"_\", names(values)))",
    "}",
    "small <- check(\"small\", shared, shared, 10000L)",
    "large <- check(\"large\", c(shared, paste0(\"zS\", 1:26)),",
    "  c(shared, paste0(\"zD\", 1:278)), 10000L)",
    "rev_small <- check_reverse(\"rev_small\", 1L)",
    "rev_large <- check_reverse(\"rev_large\", 100L)",
    "all <- c(small, large, rev_small, rev_large)",
    "cat(\"RESULT\", paste(paste0(names(all), \"=\", all), collapse = \" \"),",
    "  \"\\n\")"
  ), script)
  run <- function(locale) {
    env <- c("R_TESTS=", paste0("AAPA_GUARD_ROOT=", root))
    if (.Platform$OS.type == "windows") {
      cluster <- parallel::makePSOCKcluster(1, env = env)
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      out <- unlist(parallel::clusterCall(
        cluster,
        function(path, locale) {
          Sys.setlocale("LC_ALL", locale)
          utils::capture.output(source(path))
        },
        script,
        locale
      ))
    } else {
      output <- tempfile()
      on.exit(unlink(output), add = TRUE)
      status <- suppressWarnings(system2(
        file.path(R.home("bin"), "Rscript"), shQuote(script),
        stdout = output, stderr = output,
        env = c(paste0("LC_ALL=", locale), env)
      ))
      out <- if (file.exists(output)) readLines(output, warn = FALSE) else character()
      if (!identical(as.integer(status), 0L)) {
        fail(paste(c("child process failed:", out), collapse = "\n"))
        return(NULL)
      }
    }
    line <- grep("^RESULT ", out, value = TRUE)
    expect_length(line, 1L)
    if (length(line) != 1L) {
      return(NULL)
    }
    fields <- strsplit(sub("^RESULT ", "", line), " ", fixed = TRUE)[[1L]]
    stats::setNames(
      as.list(sub("^[^=]*=", "", fields)),
      sub("=.*$", "", fields)
    )
  }

  # Control: every reversed pair folds, so the built table, counter and
  # preflight all read 36 for the nine-id set and 10,000 for the 35 x 287
  # roster. The UTF-8 run must reproduce these exact counts.
  control <- run("C")
  if (is.null(control)) {
    return(invisible(NULL))
  }
  expect_identical(control$small_collate, "C")
  expect_identical(control$small_built, "36")
  expect_identical(control$small_count, "36")
  expect_identical(control$small_bound, "exact")
  expect_identical(control$small_demand, "36")
  expect_identical(control$small_exact, "TRUE")
  expect_identical(control$small_refused, "FALSE")
  expect_identical(control$large_built, "10000")
  expect_identical(control$large_count, "10000")
  expect_identical(control$large_bound, "exact")
  expect_identical(control$large_demand, "10000")
  expect_identical(control$large_exact, "TRUE")
  expect_identical(control$large_refused, "FALSE")

  # Under C the reverse row folds into the recorded pair, so both families
  # build one row (10,000 in the roster) and the bound is one above that,
  # never below it. No family is skipped: every bound exceeds the best count
  # already measured.
  expect_identical(control$rev_small_base_actual, "1")
  expect_identical(control$rev_small_target_actual, "1")
  expect_identical(control$rev_small_upper, "2")
  expect_identical(control$rev_small_upper_ok, "TRUE")
  expect_identical(control$rev_small_admit_bound, "exact")
  expect_identical(control$rev_small_admit_size, "1")
  expect_identical(control$rev_small_fwd_max, "1")
  expect_identical(control$rev_small_fwd_bound, "exact")
  expect_identical(control$rev_small_fwd_complete, "TRUE")
  expect_identical(control$rev_small_bwd_max, "1")
  expect_identical(control$rev_small_bwd_base_bound, "exact")
  expect_identical(control$rev_small_skip_bwd_ok, "TRUE")
  expect_identical(control$rev_large_base_actual, "10000")
  expect_identical(control$rev_large_target_actual, "10000")
  expect_identical(control$rev_large_upper, "10001")
  expect_identical(control$rev_large_upper_ok, "TRUE")
  expect_identical(control$rev_large_admit_bound, "exact")
  expect_identical(control$rev_large_admit_size, "10000")
  expect_identical(control$rev_large_fwd_max, "10000")
  expect_identical(control$rev_large_fwd_bound, "exact")
  expect_identical(control$rev_large_bwd_max, "10000")
  expect_identical(control$rev_large_bwd_base_bound, "exact")
  expect_identical(control$rev_large_skip_bwd_ok, "TRUE")

  # Radix ordering makes every key and all downstream counts identical under
  # the UTF-8 locale, even where the locale's whole-vector comparison ties.
  tied <- run("en_US.UTF-8")
  if (is.null(tied)) {
    return(invisible(NULL))
  }
  expect_match(tied$small_collate, "en_US", fixed = TRUE)
  expect_identical(tied$small_built, "36")
  expect_identical(tied$large_built, "10000")
  expect_identical(tied$rev_small_target_actual, "1")
  expect_identical(tied$rev_large_target_actual, "10000")
  fields <- names(control)[!grepl("_(collate|sorteq)$", names(control))]
  expect_identical(tied[fields], control[fields])
})
test_that("a large id rectangle is walked in chunks and never counted short", {
  testthat::skip_on_cran()
  # The review's roster: every sire and dam id carries ":", and every row is
  # keyed with the builder's own function. Ten thousand one ids a side is a
  # 100,020,001-row rectangle; the counter must not build its index vectors
  # whole. A smaller roster of the same shape is used here -- the walk's cost
  # per chunk does not depend on the rectangle -- and the chunk size is
  # measured at the key function itself.
  n <- 2001L
  sire <- paste0("S:", seq_len(n))
  dam <- paste0("D:", seq_len(n))
  genotype <- .guard_genotype(c(sire, dam, "A1", "A2", "T1"))
  catalog <- .guard_catalog(sire, dam, genotype)
  entries <- .normalize_parents(
    list(F = list(family_id = "F", sire_id = sire[[1L]], dam_id = dam[[1L]])),
    genotype
  )
  ref_sibs <- .normalize_ref_sibs(.guard_ref_sibs("F", c("A1", "A2")), genotype)
  key_sizes <- integer(0)
  real_keys <- .row_keys
  demand <- testthat::with_mocked_bindings(
    .parent_pair_grid_demand(
      entries, catalog, ref_sibs, genotype, 1L, limit = 10000L
    ),
    .row_keys = function(sire_id, dam_id) {
      key_sizes <<- c(key_sizes, length(sire_id))
      real_keys(sire_id, dam_id)
    },
    .package = test_pkg_name()
  )
  expect_gte(length(key_sizes), 1L)
  expect_lte(max(key_sizes), .pair_key_chunk)
  expect_false(demand$demand_exact)
  expect_gt(demand$pair_demand, 10000)
  condition <- tryCatch(
    .check_parent_pair_grid(entries, catalog, 10000L, ref_sibs, genotype, 1L),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  expect_match(conditionMessage(condition), "at least", fixed = TRUE)

  # The review measured real key calls, not only the enumerator. The honest
  # reading of an admitted family: no source row is keyed and no rectangle is
  # walked, but the plan still keys its recorded row once, and the figure it
  # reports is an upper bound rather than a count -- the source rows plus the
  # recorded row, with no membership deduction (5000 + 1 and 50 + 1 below).
  # Both under-limit shapes cost exactly that one key; neither walks a chunk.
  count_keys <- function(entries, catalog, ref_sibs, genotype, limit) {
    enumerated <- 0L
    scalar <- 0L
    real_keys <- .row_keys
    real_scalar <- .parent_pair_key
    demand <- testthat::with_mocked_bindings(
      .parent_pair_grid_demand(
        entries, catalog, ref_sibs, genotype, 1L, limit = limit
      ),
      .row_keys = function(sire_id, dam_id) {
        enumerated <<- enumerated + 1L
        real_keys(sire_id, dam_id)
      },
      .parent_pair_key = function(sire_id, dam_id) {
        scalar <<- scalar + 1L
        real_scalar(sire_id, dam_id)
      },
      .package = test_pkg_name()
    )
    list(demand = demand, enumerated = enumerated, scalar = scalar)
  }
  admitted <- function(sire, dam) {
    genotype <- .guard_genotype(c(sire, dam, "A1", "A2", "T1"))
    catalog <- .guard_catalog(sire, dam, genotype)
    entries <- .normalize_parents(
      list(F = list(
        family_id = "F", sire_id = sire[[1L]], dam_id = dam[[1L]]
      )),
      genotype
    )
    ref_sibs <- .normalize_ref_sibs(
      .guard_ref_sibs("F", c("A1", "A2")), genotype
    )
    count_keys(entries, catalog, ref_sibs, genotype, 10000L)
  }
  special <- admitted(paste0("S:", seq_len(100L)), paste0("D:", seq_len(50L)))
  expect_identical(special$enumerated, 0L)
  expect_identical(special$scalar, 1L)
  expect_equal(special$demand$pair_demand, 5001)
  expect_false(special$demand$demand_exact)
  ordinary <- admitted(paste0("S", seq_len(10L)), paste0("D", seq_len(5L)))
  expect_identical(ordinary$enumerated, 0L)
  expect_identical(ordinary$scalar, 1L)
  expect_equal(ordinary$demand$pair_demand, 51)
  expect_false(ordinary$demand$demand_exact)
})

test_that("a floor from an early stop is never reported as an exact size", {
  # The review's public mixed input: 257 "S:" sires and 257 "D:" dams, F0001
  # with both parents in the pools, F0002 whose registered sire LOST has an
  # all-missing genotype and leaves the search pool, and F0003 with no
  # recorded parent. The first two-parent family stops the walk once it passes
  # the budget, so F0002 is never counted; with LOST carrying no genetic
  # evidence, F0002 is one-parent and its real table is 515 rows. The batch
  # figure must stay a floor -- "at least 66,049" -- and must not turn exact
  # just because the later zero-parent grid is exact on its own.
  n <- 257L
  sire <- paste0("S:", seq_len(n))
  dam <- paste0("D:", seq_len(n))
  ref_sib_ids <- paste0("A", 1:6)
  ids <- c(sire, dam, "LOST", ref_sib_ids, "T1")
  genotype <- matrix(0, length(ids), 2L, dimnames = list(ids, c("M1", "M2")))
  genotype["LOST", ] <- NA_real_
  parents <- list(
    F0001 = list(family_id = "F0001", sire_id = sire[[1L]], dam_id = dam[[1L]]),
    F0002 = list(family_id = "F0002", sire_id = "LOST", dam_id = dam[[1L]]),
    F0003 = list(
      family_id = "F0003", sire_id = NA_character_, dam_id = NA_character_
    )
  )
  ref_sibs <- data.frame(
    individual_id = ref_sib_ids, family_id = rep(names(parents), each = 2L),
    weight = 1
  )
  catalog <- .guard_catalog(sire, dam, genotype)
  entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  pools <- .parent_search_pools(entries, catalog)
  plan <- .parent_candidate_plan(entries$F0002, pools$sire, pools$dam)
  real_rows <- nrow(.build_parent_candidates(plan))
  demand <- .parent_pair_grid_demand(
    entries, catalog, ref_sib_table, genotype, 1L, limit = 10000L
  )
  expect_equal(real_rows, 2 * n + 1L)
  expect_equal(demand$demand, n * n)
  expect_false(demand$demand_exact)
  expect_identical(demand$pair_source, "zero")

  condition <- tryCatch(
    suppressMessages(assign_families(genotype, parents, ref_sibs, test_ids = "T1",
                       candidate_parents = catalog, backend = "R", control = list(
                         min_effective_markers = 1L))),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, paste0("at least ", n * n), fixed = TRUE)
  expect_false(grepl("compares 66049", message, fixed = TRUE))
})

test_that("a floor is prose, never a code argument", {
  # The review's no-catalog input: the count stops at 65,536 and the message
  # used to offer `max_parent_pairs = at least 65536`, which does not parse
  # and is not a sufficient limit either (the real table is 66,050). A floor
  # now appears only in the detail line, with an instruction to choose a
  # limit that has been shown to be large enough and to check the truncation
  # flags afterwards.
  n <- 257L
  sire <- paste0("S:", seq_len(n))
  dam <- paste0("D:", seq_len(n))
  genotype <- .guard_genotype(c(sire, dam, "A1", "A2", "T1"))
  parents <- lapply(seq_len(n), function(index) {
    list(
      family_id = sprintf("F%04d", index), sire_id = sire[[index]],
      dam_id = dam[[index]]
    )
  })
  names(parents) <- vapply(parents, `[[`, character(1), "family_id")
  entries <- .normalize_parents(parents, genotype)
  condition <- tryCatch(
    .check_parent_pair_grid(entries, NULL, 10000L, NULL, genotype, 1L),
    error = function(e) e
  )
  expect_s3_class(condition, "sibswift_parent_pairs_exceeded")
  message <- conditionMessage(condition)
  expect_match(message, "at least 65536", fixed = TRUE)
  expect_false(grepl("max_parent_pairs = at least", message, fixed = TRUE))
  quoted <- regmatches(message, gregexpr("`[^`]+`", message))[[1L]]
  expect_length(quoted[startsWith(quoted, "`ref_check <-")], 0L)
  expect_match(message, "candidate_truncated", fixed = TRUE)
  expect_match(message, "floor, not a sufficient limit", fixed = TRUE)

  # An exact count still offers the recovery snippet, and it parses. The
  # target's 120 x 120 grid is 14,400 rows; no family stops early, so the
  # batch figure is exact and the number may enter the code.
  m <- 120L
  sire2 <- paste0("T", seq_len(m))
  dam2 <- paste0("U", seq_len(m))
  genotype2 <- .guard_genotype(c(sire2, dam2, "A1", "A2", "T1"))
  parents2 <- c(
    lapply(seq_len(m), function(index) {
      list(family_id = sprintf("S%03d", index), sire_id = sire2[[index]])
    }),
    lapply(seq_len(m), function(index) {
      list(family_id = sprintf("D%03d", index), dam_id = dam2[[index]])
    }),
    list(TARGET = list(
      family_id = "TARGET", sire_id = sire2[[1L]], dam_id = dam2[[1L]]
    ))
  )
  names(parents2) <- vapply(parents2, `[[`, character(1), "family_id")
  entries2 <- .normalize_parents(parents2, genotype2)
  condition2 <- tryCatch(
    .check_parent_pair_grid(entries2, NULL, 100L, NULL, genotype2),
    error = function(e) e
  )
  expect_s3_class(condition2, "sibswift_parent_pairs_exceeded")
  message2 <- conditionMessage(condition2)
  expect_match(message2, "max_parent_pairs = 14400", fixed = TRUE)
  quoted2 <- regmatches(message2, gregexpr("`[^`]+`", message2))[[1L]]
  code <- quoted2[startsWith(quoted2, "`ref_check <-")]
  expect_length(code, 1L)
  expect_silent(parse(text = substring(code, 2L, nchar(code) - 1L)))
})
