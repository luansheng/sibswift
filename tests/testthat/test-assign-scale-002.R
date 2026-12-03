testthat::skip_on_cran()
# ASSIGN-SCALE-002: the full-scope bounded serial-R first pass defers its
# Mendelian-conflict computation until the original top-k slots are fixed.
# These tests exercise the exact fill, its axis checks and the public
# candidate-aware result; old/new raw-byte evidence is kept separately in
# coordination/reports/ASSIGN-SCALE-002.

.scale2_child <- function(sire, dam) {
  stats::rbinom(length(sire), 1L, sire / 2) +
    stats::rbinom(length(dam), 1L, dam / 2)
}

.scale2_scenario <- function(seed = 20261020L, n_markers = 120L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  sire_ids <- c("S1", "S2", "SX", "SY", "SZ")
  dam_ids <- c("D1", "D2", "DX", "DY", "DZ", "DX2")
  parent_ids <- c(sire_ids, dam_ids)
  parent_geno <- matrix(
    stats::rbinom(length(parent_ids) * n_markers, 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  parent_geno["DX2", ] <- parent_geno["DX", ]
  parent_geno[, seq_len(5L)] <- 0
  mixed <- .scale2_child(parent_geno["SX", ], parent_geno["DX", ])
  mixed[seq_len(5L)] <- 1
  mixed[6:10] <- NA_real_
  test_geno <- rbind(
    T_X1 = .scale2_child(parent_geno["SX", ], parent_geno["DX", ]),
    T_X2 = .scale2_child(parent_geno["SY", ], parent_geno["DY", ]),
    T_X3 = .scale2_child(parent_geno["SZ", ], parent_geno["DZ", ]),
    T_F1 = .scale2_child(parent_geno["S1", ], parent_geno["D1", ]),
    T_IMPOSSIBLE = rep(1, n_markers),
    T_MISS = rep(NA_real_, n_markers),
    T_MIX = mixed
  )
  ref_sib_geno <- rbind(
    A1 = .scale2_child(parent_geno["S1", ], parent_geno["D1", ]),
    A2 = .scale2_child(parent_geno["S2", ], parent_geno["D2", ])
  )
  genotype <- rbind(parent_geno, test_geno, ref_sib_geno)
  storage.mode(genotype) <- "numeric"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F1", "F2"),
      sire_id = c("S1", "S2"),
      dam_id = c("D1", "D2"),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c("A1", "A2"),
      family_id = c("F1", "F2"),
      stringsAsFactors = FALSE
    ),
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    test_ids = c(
      "T_X1", "T_X2", "T_X3", "T_F1", "T_IMPOSSIBLE", "T_MISS", "T_MIX"
    ),
    population_af = rep(0.5, n_markers)
  )
}

.scale2_catalog <- function(scenario) {
  sibswift:::.build_candidate_parents(
    role_table = data.frame(
      sample_id = c(scenario$sire_ids, scenario$dam_ids),
      role = rep(
        c("SIRE", "DAM"),
        c(length(scenario$sire_ids), length(scenario$dam_ids))
      ),
      stringsAsFactors = FALSE
    ),
    genotype = scenario$genotype
  )
}

.scale2_assign <- function(scenario, candidates, store = FALSE) {
  suppressMessages(assign_families(
    scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    candidate_parents = candidates,
    population_af = scenario$population_af,
    error_rate = rep(0.01, ncol(scenario$genotype)),
    top_k = 5L,
    backend = "R",
    n_cores = 1L,
    control = list(
      min_effective_markers = 20L,
      store_full_matrices = store,
      error_consistency = "summary"
    )
  ))
}

# A small hand-shaped state: candidate 2 is in two rows/slots, candidate 1
# appears twice, candidate 3 appears in two rows, and one row has two empty
# slots. T3 has no observed genotype, so its direct conflict is a legitimate
# NA with effective count 0.
.scale2_state_fixture <- function() {
  genotype <- matrix(
    c(
      0, 0, 1, 1, 0, 2,
      2, 0, 1, 2, 2, 0,
      1, 1, 0, 0, 1, 1,
      0, 1, 1, 0, 0, 1,
      2, 2, 1, 1, 2, 2,
      NA, NA, NA, NA, NA, NA
    ),
    ncol = 6L,
    byrow = TRUE,
    dimnames = list(c("S1", "D1", "S2", "D2", "T1", "T2"),
                    paste0("M", seq_len(6L)))
  )
  genotype <- rbind(genotype, T3 = rep(NA_real_, 6L))
  candidates <- data.frame(
    proposed_family_id = c("V1", "V2", "V3"),
    sire_id = c("S1", "S2", "S1"),
    dam_id = c("D1", "D2", "D2"),
    stringsAsFactors = FALSE
  )
  state <- .cross_state_new(
    test_ids = c("T1", "T2", "T3"),
    x_ids = c("V1", "V2", "V3"),
    top_k = 3L
  )
  state$slot_candidate[] <- NA_integer_
  state$slot_candidate[1, 1:2] <- c(1L, 2L)
  state$slot_candidate[2, ] <- c(2L, 1L, 3L)
  state$slot_candidate[3, 2] <- 3L
  state$slot_effective[] <- matrix(
    c(10L, 20L, 30L, 40L, 50L, 60L, 70L, 80L, 90L),
    nrow = 3L
  )
  list(genotype = genotype, candidates = candidates, state = state)
}

test_that("deferred conflict fill covers every occupied slot", {
  fixture <- .scale2_state_fixture()
  state <- fixture$state
  before_slots <- state$slot_candidate
  filled <- .cross_fill_slot_conflicts(
    state = state,
    candidates = fixture$candidates,
    genotype = fixture$genotype,
    test_ids = c("T1", "T2", "T3"),
    backend = "R"
  )
  expect_identical(filled$slot_candidate, before_slots)
  expect_identical(filled$slot_conflict[1, 3], NA_real_)
  expect_identical(filled$slot_conflict[3, 1], NA_real_)
  expect_identical(filled$slot_conflict_effective[1, 3], NA_integer_)
  expect_identical(filled$slot_conflict_effective[3, 1], NA_integer_)

  for (row in seq_len(nrow(before_slots))) {
    for (slot in seq_len(ncol(before_slots))) {
      candidate <- before_slots[row, slot]
      if (is.na(candidate)) {
        next
      }
      parent <- .cross_parents(
        fixture$candidates[candidate, , drop = FALSE],
        fixture$genotype
      )
      direct <- .conflict_prepared(
        fixture$genotype, parent, test_ids = c("T1", "T2", "T3")[row],
        backend = "R"
      )
      effective <- attr(direct, "effective_marker_count")
      expect_identical(
        filled$slot_conflict[row, slot],
        direct[1L, fixture$candidates$proposed_family_id[[candidate]]]
      )
      expect_identical(
        filled$slot_conflict_effective[row, slot],
        effective[1L, fixture$candidates$proposed_family_id[[candidate]]]
      )
    }
  }
  expect_true(is.na(filled$slot_conflict[3, 2]))
  expect_identical(filled$slot_conflict_effective[3, 2], 0L)
})

test_that("deferred fill stops on a wrong conflict axis", {
  fixture <- .scale2_state_fixture()
  testthat::local_mocked_bindings(
    .conflict_prepared = function(...) {
      out <- matrix(0, nrow = 1L, ncol = 1L,
                    dimnames = list("T1", "WRONG"))
      attr(out, "effective_marker_count") <- out
      out
    },
    .package = "sibswift"
  )
  expect_error(
    .cross_fill_slot_conflicts(
      state = fixture$state,
      candidates = fixture$candidates,
      genotype = fixture$genotype,
      test_ids = c("T1", "T2", "T3"),
      backend = "R"
    ),
    "unexpected test or candidate axis"
  )
})

test_that("public bounded top-k carries the direct conflict values", {
  scenario <- .scale2_scenario()
  candidates <- .scale2_catalog(scenario)
  result <- .scale2_assign(scenario, candidates)
  expect_true(inherits(validate_result_object(result), "sibswift_result"))
  expect_identical(result$params$n_mating_candidates_examined, 28L)
  expect_identical(nrow(result$topk[["T_MISS"]]), 0L)
  for (id in names(result$topk)) {
    table <- result$topk[[id]]
    for (row in seq_len(nrow(table))) {
      family <- as.character(table$family_id[[row]])
      if (!family %in% candidates$proposed_family_id) {
        next
      }
      parent <- .cross_parents(
        candidates[candidates$proposed_family_id == family, , drop = FALSE],
        scenario$genotype
      )
      direct <- .conflict_prepared(
        scenario$genotype, parent, test_ids = id, backend = "R"
      )
      expect_identical(
        table$conflict[[row]],
        direct[1L, family]
      )
      expect_true(is.finite(table$effective_marker_count[[row]]))
    }
  }
  expect_true(nrow(result$topk[["T_IMPOSSIBLE"]]) >= 1L)
  expect_true(any(grepl("no_parent_pair_passes_absolute_gates",
                        result$assignment$reject_reason, fixed = TRUE)))
  tied <- result$topk[["T_X1"]]
  expect_identical(tied$conflict[1:2], c(0, 0))
  expect_identical(tied$family_id[1:2],
                   c("VIRTUAL:SXxDX", "VIRTUAL:SXxDX2"))
})

test_that("a forced multi-block bounded scan keeps the same slots and fill", {
  scenario <- .scale2_scenario()
  candidates <- .scale2_catalog(scenario)
  whole <- .scale2_assign(scenario, candidates)
  budget <- 134295457
  blocked <- withr::with_options(
    list(sibswift.cross_block_bytes = budget),
    .scale2_assign(scenario, candidates)
  )
  expect_gt(length(unique(blocked$params$cross_blocks$block)), 1L)
  expect_identical(blocked$topk, whole$topk)
  expect_identical(blocked$assignment, whole$assignment)
  expect_identical(blocked$params$n_mating_candidates_examined,
                   whole$params$n_mating_candidates_examined)
})

test_that("deferral is limited to serial-R bounded runs", {
  scenario <- .scale2_scenario()
  candidates <- .scale2_catalog(scenario)
  called <- FALSE
  original <- sibswift:::.cross_fill_slot_conflicts
  testthat::local_mocked_bindings(
    .cross_fill_slot_conflicts = function(...) {
      called <<- TRUE
      original(...)
    },
    .package = "sibswift"
  )
  .scale2_assign(scenario, candidates)
  expect_true(called)
  called <- FALSE
  .scale2_assign(scenario, candidates, store = TRUE)
  expect_false(called)
})
