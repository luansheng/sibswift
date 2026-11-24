# ============================================================================
# test-ref_check-completion-candidates.R — Completion candidates for 1P+kO families
# ============================================================================

.completion_case_genotypes <- function(seed = 11, n_marker = 100L) {
  set.seed(seed)
  make_child <- function(sire, dam) {
    rbinom(n_marker, 1, sire / 2) + rbinom(n_marker, 1, dam / 2)
  }
  grand_sire <- rbinom(n_marker, 2, 0.5)
  grand_dam <- rbinom(n_marker, 2, 0.5)
  true_sire <- make_child(grand_sire, grand_dam)
  dam <- rbinom(n_marker, 2, 0.5)
  other_dam <- rbinom(n_marker, 2, 0.5)
  genotype <- rbind(
    TRUE_S = true_sire,
    D = dam,
    D2 = other_dam,
    A1 = make_child(true_sire, dam),
    A2 = make_child(true_sire, dam),
    B1 = make_child(true_sire, other_dam)
  )
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  storage.mode(genotype) <- "numeric"
  genotype
}

.completion_case_parents <- function() {
  data.frame(
    family_id = c("F1", "F2"),
    sire_id = c(NA_character_, "TRUE_S"),
    dam_id = c("D", "D2"),
    stringsAsFactors = FALSE
  )
}

.completion_case_check <- function(genotype, ref_sibs) {
  suppressMessages(sibswift_check_references(
    genotype,
    .completion_case_parents(),
    ref_sibs,
    population_af = rep(0.5, ncol(genotype)),
    error_rate = 0.05,
    ref_sib_contamination = 0.05,
    min_effective_markers = 20
  ))
}

test_that("1P+kO (k >= 2) grids include completion candidates on the missing side", {
  genotype <- .completion_case_genotypes()
  parent_entries <- .normalize_parents(.completion_case_parents(), genotype)
  sire_pool <- .role_parent_pool(parent_entries, "sire")
  dam_pool <- .role_parent_pool(parent_entries, "dam")

  grid <- .parent_candidates(
    parent = parent_entries[["F1"]],
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    max_parent_pairs = 10000L,
    completion_search = TRUE
  )$table

  completion <- grid[grid$candidate_type == "completion", ]
  expect_identical(completion$sire_id, "TRUE_S")
  expect_identical(completion$dam_id, "D")
  expect_true(all(grid$dam_id[grid$candidate_type == "alternative"] != "D" |
                    is.na(grid$sire_id[grid$candidate_type == "alternative"])))
  expect_identical(grid$candidate_type[[1L]], "recorded")

  no_completion <- .parent_candidates(
    parent = parent_entries[["F1"]],
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    max_parent_pairs = 10000L,
    completion_search = FALSE
  )$table
  expect_false(any(no_completion$candidate_type == "completion"))
  expect_identical(nrow(no_completion), length(dam_pool))
})

test_that("ref_check names the genotyped missing-side parent as a completion alternative", {
  genotype <- .completion_case_genotypes()
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  ref_check <- .completion_case_check(genotype, ref_sibs)
  row <- ref_check$parents[ref_check$parents$family_id == "F1", ]

  expect_identical(row$status, "POSSIBLE_ERROR")
  expect_identical(row$best_alternative_type, "completion")
  expect_identical(row$best_alternative_sire, "TRUE_S")
  expect_identical(row$best_alternative_dam, "D")
})

test_that("1P+1O families skip the completion search", {
  genotype <- .completion_case_genotypes()
  ref_sibs <- data.frame(
    individual_id = "A1",
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  ref_check <- .completion_case_check(genotype, ref_sibs)
  row <- ref_check$parents[ref_check$parents$family_id == "F1", ]

  expect_false(identical(row$best_alternative_type, "completion"))
  expect_true(is.na(row$best_alternative_sire) || row$best_alternative_sire != "TRUE_S")
})

test_that("2P and 0P grids are unchanged by the completion search", {
  genotype <- .completion_case_genotypes()
  parent_entries <- .normalize_parents(.completion_case_parents(), genotype)
  sire_pool <- .role_parent_pool(parent_entries, "sire")
  dam_pool <- .role_parent_pool(parent_entries, "dam")

  grid_2p <- .parent_candidates(
    parent = parent_entries[["F2"]],
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    max_parent_pairs = 10000L,
    completion_search = TRUE
  )$table
  expect_false(any(grid_2p$candidate_type == "completion"))
  expect_identical(
    nrow(grid_2p),
    length(sire_pool) * length(dam_pool) + 1L - 1L
  )

  parent_0p <- list(sire_id = NA_character_, dam_id = NA_character_)
  grid_0p <- .parent_candidates(
    parent = parent_0p,
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    max_parent_pairs = 10000L,
    completion_search = TRUE
  )$table
  expect_identical(nrow(grid_0p), 1L)
  expect_identical(grid_0p$candidate_type, "recorded")
})

test_that("completion-driven POSSIBLE_ERROR keeps the recorded parent record", {
  # A `completion` alternative fixes the recorded-side parent and supplies only
  # the missing side, so it does not constitute evidence that the recorded side
  # is wrong. The status still reports POSSIBLE_ERROR for review, but the record
  # action must not clear the recorded-side parent -- otherwise, under
  # "1P alternating records x shared parent pool", correctly recorded parents
  # would be systematically dropped.
  genotype <- .completion_case_genotypes()
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  ref_check <- .completion_case_check(genotype, ref_sibs)
  row <- ref_check$parents[ref_check$parents$family_id == "F1", ]
  expect_identical(row$status, "POSSIBLE_ERROR")
  expect_identical(row$best_alternative_type, "completion")

  actions <- .parent_record_actions(
    ref_check$parents,
    allow_unverified_parents = FALSE
  )
  expect_identical(actions$action[actions$family_id == "F1"], "keep")
  expect_false(any(actions$isolated_sire[actions$family_id == "F1"]))
  expect_false(any(actions$isolated_dam[actions$family_id == "F1"]))
  # The recorded-side parent is kept in place: F1's recorded dam "D" must not be
  # cleared.
  expect_identical(ref_check$checked_parents[["F1"]]$dam_id, "D")
  expect_true(is.na(ref_check$checked_parents[["F1"]]$sire_id))
})

test_that("contradicted records are still cleared or isolated", {
  # Boundary: `keep` applies only to completion-driven POSSIBLE_ERROR; the
  # clearing/isolating actions for contradicted decisions (CONTRADICTED) must
  # stay unchanged.
  parent_check <- data.frame(
    family_id = c("A", "B", "C", "D", "E"),
    status = c(
      "CONTRADICTED", "CONTRADICTED", "CONTRADICTED",
      "POSSIBLE_ERROR", "POSSIBLE_ERROR"
    ),
    best_alternative_type = c(
      "unsampled", "half_sib_missing_sire", "half_sib_missing_dam",
      "completion", "alternative"
    ),
    stringsAsFactors = FALSE
  )
  actions <- .parent_record_actions(
    parent_check,
    allow_unverified_parents = FALSE
  )
  expect_identical(
    actions$action,
    c("isolate_both", "isolate_sire", "isolate_dam", "keep", "clear")
  )
})

test_that("a completion alternative never rescues a CONTRADICTED record", {
  # Intersection: the completion-driven action downgrade carries a
  # `status == "POSSIBLE_ERROR"` guard, so when the same terminal candidate type
  # lands on a `CONTRADICTED` record, the record-level downgrade of §6.3 still
  # applies.
  parent_check <- data.frame(
    family_id = c("F1", "F2"),
    status = c("CONTRADICTED", "CONTRADICTED"),
    best_alternative_type = c("completion", "alternative"),
    stringsAsFactors = FALSE
  )
  actions <- .parent_record_actions(
    parent_check,
    allow_unverified_parents = FALSE
  )
  expect_identical(actions$action, c("clear", "clear"))
  expect_false(any(actions$isolated_sire))
  expect_false(any(actions$isolated_dam))
})

test_that("the completion keep rule survives record-action precedence", {
  # This rule is assigned before `preserve`/`trusted`/`CONTRADICTED`; pin that
  # it is not overwritten with `allow_unverified_parents` open and adjacent
  # statuses coexisting.
  parent_check <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    status = c(
      "POSSIBLE_ERROR", "POSSIBLE_ERROR",
      "INSUFFICIENT_INFORMATION", "CONTRADICTED"
    ),
    best_alternative_type = c("completion", "alternative", "completion", "completion"),
    stringsAsFactors = FALSE
  )
  actions <- .parent_record_actions(
    parent_check,
    allow_unverified_parents = TRUE
  )
  expect_identical(actions$action, c("keep", "clear", "keep", "clear"))
})
