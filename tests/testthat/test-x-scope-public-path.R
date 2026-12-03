testthat::skip_on_cran()
# test-x-scope-public-path.R — the screened scope through `assign_families()`.
#
# These cases are the review's counterexamples kept as regressions:
#
# * A pair budget can cut a combination while both of its parents already have
#   scored rows. The earlier omission check tested "parent never seen", found
#   nothing, and certified a scan with an unscored pair. The screened run then
#   published a family the full run refuses, breaking S_screened subset S_full.
# * The per-marker envelope is a ranking device, not an interval proof. A
#   deliberately low bound must not be able to certify a partial scan.
# * A legal X universe with no scorable registered family used to fail inside
#   the screen because the reserved family axis was NULL, while the full run
#   handled the same input.
# * A 0P+1O family whose rescan has no candidate axis must leave a per-family
#   record instead of disappearing into an empty table.

.reg_genotype <- function(n_marker = 100L) {
  ids <- c("S1", "S2", "S3", "D1", "D2", "D3", "TEST")
  genotype <- matrix(
    1, length(ids), n_marker,
    dimnames = list(ids, paste0("m", seq_len(n_marker)))
  )
  genotype["S3", ] <- 0
  genotype["D3", ] <- 2
  ref_sibs <- matrix(
    1, 3L, n_marker,
    dimnames = list(c("A1", "A2", "A3"), colnames(genotype))
  )
  ref_sibs[cbind(1:3, 1:3)] <- c(0, 2, 0)
  rbind(genotype, ref_sibs)
}

.reg_catalog <- function(genotype) {
  .build_candidate_parents(
    role_table = data.frame(
      sample_id = rownames(genotype)[1:6],
      role = rep(c("SIRE", "DAM"), each = 3L)
    ),
    genotype = genotype
  )
}

.reg_params <- function(ref_sib_ids = c("A1", "A2", "A3"), backend = "cpp") {
  genotype <- .reg_genotype()
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = "F", sire_id = NA_character_, dam_id = NA_character_
    ),
    ref_sibs = data.frame(
      individual_id = ref_sib_ids, family_id = "F"
    ),
    test_ids = "TEST",
    candidate_parents = .reg_catalog(genotype),
    error_rate = rep(0.001, ncol(genotype)),
    population_af = rep(c(0.49, 0.51), length.out = ncol(genotype)),
    reference_policy = "strict",
    control = list(
      min_effective_markers = 10L,
      single_parent_cluster_check = FALSE,
      cluster_self_only = FALSE
    ),
    backend = backend
  )
}

.reg_budget <- list(
  sibswift.x_screen_top = 2L,
  sibswift.x_screen_slack = 0,
  sibswift.x_expand = 1L,
  sibswift.x_expand_rounds = 1L,
  sibswift.x_expand_pairs = 4
)

.reg_run <- function(params, scope, options = list()) {
  withr::with_options(
    c(list(sibswift.x_scope = scope), options),
    suppressMessages(do.call(assign_families, params))
  )
}

.reg_screened_only <- function(full, screened) {
  published <- function(result) {
    assignment <- result$assignment
    keep <- assignment$status == "ASSIGNED"
    paste(
      assignment$individual_id[keep],
      assignment$assigned_family[keep],
      sep = "\r"
    )
  }
  !(published(screened) %in% published(full))
}

test_that("a truncated budget cannot publish a binding the full scan refuses", {
  # The screen keeps S1 and S2. The expansion adds one parent per side and the
  # four-pair budget runs out after eight of the nine legal pairs. S3xD3 is the
  # unscored pair; S3 and D3 both already appear in scored rows, so the old
  # "never seen" check saw no omission at all.
  for (backend in c("cpp", "R")) {
    params <- .reg_params(backend = backend)
    full <- .reg_run(params, "full", .reg_budget)
    screened <- .reg_run(params, "screened", .reg_budget)
    full_row <- full$assignment
    screen_row <- screened$assignment
    expect_identical(full_row$status, "REJECT")
    expect_identical(full_row$top1_family, "VIRTUAL:S3xD3")
    expect_true(grepl(
      "new_mating_candidate", full_row$reject_reason, fixed = TRUE
    ))
    # The screened run cannot see the unscored pair, so the business family
    # takes the top; the certificate must refuse the binding anyway.
    expect_identical(screen_row$status, "REJECT")
    expect_identical(screen_row$assigned_family, "REJECT")
    expect_true(grepl(
      "x_search_incomplete", screen_row$reject_reason, fixed = TRUE
    ))
    expect_false(screen_row$x_search_certified)
    expect_false(screen_row$x_search_top1_proven)
    expect_false(screen_row$x_search_exact)
    expect_true(screen_row$x_search_incomplete)
    expect_equal(screen_row$x_scored_pairs, 8L)
    expect_equal(screen_row$x_legal_universe, 9L)
    expect_identical(
      screen_row$x_search_stop_reason, "budget_exhausted"
    )
    expect_false(any(.reg_screened_only(full, screened)))
    # The X portion of `topk` holds only the scored pairs. The coverage marker
    # travels with every top-k row so the partial ranking cannot be read as
    # the full scan's top-k; the full run keeps its original columns.
    partial_topk <- screened$topk[["TEST"]]
    expect_true("x_search_incomplete" %in% names(partial_topk))
    expect_true(all(partial_topk$x_search_incomplete))
    # A partial scan proves no rank, including the first one. The X rows say so
    # on every row; a business row has no X ranking to prove and stays NA.
    x_rows <- grepl("^VIRTUAL:", partial_topk$family_id)
    expect_true(all(partial_topk$x_topk_proven[x_rows] %in% FALSE))
    expect_true(all(is.na(partial_topk$x_topk_proven[!x_rows])))
    expect_false("x_search_incomplete" %in% names(full$topk[["TEST"]]))
    expect_false("x_topk_proven" %in% names(full$topk[["TEST"]]))
  }
})

test_that("an expansion budget stops while both parents of the missing pair were scored", {
  # The counterexample above is the same shape the omission accounting has to
  # catch when `sibswift.x_expand_pairs` truncates an expansion round: S3 has
  # scored partners (D1, D2), D3 has scored partners (S1, S2), and only S3xD3
  # was never scored. A "parent never seen" check reports no omission here; the
  # per-parent open count in `.x_verify_block()` is what bounds it.
  params <- .reg_params()
  original <- getFromNamespace(".x_verify_block", test_pkg_name())
  seen <- NULL
  screened <- testthat::with_mocked_bindings(
    .x_verify_block = function(...) {
      arguments <- list(...)
      seen <<- arguments$results
      original(...)
    },
    .package = test_pkg_name(),
    .reg_run(params, "screened", .reg_budget)
  )
  pairs <- unique(seen[, c("sire_id", "dam_id"), drop = FALSE])
  expect_equal(nrow(pairs), 8L)
  expect_false(any(pairs$sire_id == "S3" & pairs$dam_id == "D3"))
  expect_true(any(pairs$sire_id == "S3" & pairs$dam_id != "D3"))
  expect_true(any(pairs$dam_id == "D3" & pairs$sire_id != "S3"))
  row <- screened$assignment
  expect_identical(row$status, "REJECT")
  expect_false(row$x_search_exact)
  expect_true(row$x_search_incomplete)
  expect_equal(row$x_scored_pairs, 8L)
  expect_equal(row$x_legal_universe, 9L)
})

test_that("a false low omission bound cannot certify a partial scan", {
  params <- .reg_params()
  full <- .reg_run(params, "full", .reg_budget)
  original <- getFromNamespace(".x_bound_block", test_pkg_name())
  mutated <- testthat::with_mocked_bindings(
    .x_bound_block = function(...) {
      out <- original(...)
      out[] <- -Inf
      out
    },
    .package = test_pkg_name(),
    .reg_run(params, "screened", .reg_budget)
  )
  row <- mutated$assignment
  # The false bound removes every omission from the gap arithmetic. It must
  # still not certify, because the pair was never scored.
  expect_identical(row$status, "REJECT")
  expect_false(row$x_search_certified)
  expect_false(row$x_search_exact)
  expect_true(row$x_search_incomplete)
  # The false bound also reshuffles the expansion order, so the missing pair
  # count is not fixed; the invariant is that the scan stays partial.
  expect_lt(row$x_scored_pairs, row$x_legal_universe)
  expect_equal(mutated$params$x_tests_certified, 0L)
  expect_equal(mutated$params$x_tests_incomplete, 1L)
  expect_false(any(.reg_screened_only(full, mutated)))
})

test_that("a legal X universe without a scorable family runs under screened", {
  # The only family is 0P+1O: legal X pairs exist, but no registered family
  # supplies a predictive column. The screened screen receives an empty family
  # axis and must treat it as character(0), not NULL.
  params <- .reg_params(ref_sib_ids = "A1")
  full <- .reg_run(params, "full")
  screened <- .reg_run(params, "screened")
  expect_identical(full$assignment$status, "REJECT")
  expect_identical(full$assignment$top1_family, "VIRTUAL:S3xD3")
  expect_identical(screened$assignment$status, "REJECT")
  expect_identical(screened$assignment$top1_family, "VIRTUAL:S3xD3")
  expect_true(screened$assignment$x_search_exact)
  expect_false(screened$assignment$x_search_incomplete)
  expect_equal(screened$assignment$x_scored_pairs, 9L)
  expect_equal(screened$assignment$x_legal_universe, 9L)
  # The same marker is published on the top-k rows; a complete scan carries
  # FALSE, so the field reports coverage rather than merely tagging screened
  # runs.
  exact_topk <- screened$topk[["TEST"]]
  expect_true("x_search_incomplete" %in% names(exact_topk))
  expect_false(any(exact_topk$x_search_incomplete))
  # An exact scan fixes the whole ordering, so every published X row is proven,
  # not just the first one, while business rows keep NA.
  exact_x <- grepl("^VIRTUAL:", exact_topk$family_id)
  expect_true(all(exact_topk$x_topk_proven[exact_x] %in% TRUE))
  expect_true(all(is.na(exact_topk$x_topk_proven[!exact_x])))
})

test_that("a 0P+1O rescan without a candidate axis leaves a ledger row", {
  params <- .reg_params(ref_sib_ids = "A1")
  subflow <- getFromNamespace(".provisional_parent_pairs", test_pkg_name())
  empty <- getFromNamespace(".empty_cross_candidates", test_pkg_name())()
  mode_table <- data.frame(
    family_id = "F", n_ref_sibs = 1L, n_known_parents = 0L,
    stringsAsFactors = FALSE
  )
  arguments <- list(
    genotype = params$genotype,
    mode_table = mode_table,
    scoring_ref_sibs = data.frame(individual_id = "A1", family_id = "F"),
    reference_check = NULL,
    candidates = empty,
    error_rate = params$error_rate,
    population_af = params$population_af,
    backend = params$backend,
    multiplicity_correction = "log_n",
    bounded = TRUE
  )
  screened <- do.call(subflow, c(arguments, list(scope = "screened")))
  expect_identical(nrow(screened$pairs), 0L)
  expect_identical(nrow(screened$unscanned), 1L)
  expect_identical(screened$unscanned$family_id, "F")
  expect_identical(screened$unscanned$ref_sib_id, "A1")
  expect_identical(
    screened$unscanned$reason, "scope_screened_without_candidate_axis"
  )
  expect_identical(screened$unscanned$scope, "screened")
  expect_identical(screened$unscanned$n_candidates, 0L)
  expect_true(is.na(screened$unscanned$n_examined))
  # The full scope records the same gap under its own reason, so the two scopes
  # stay distinguishable without one silently returning an empty table.
  full <- do.call(subflow, c(arguments, list(scope = "full")))
  expect_identical(nrow(full$unscanned), 1L)
  expect_identical(full$unscanned$reason, "no_candidate_axis")
  expect_identical(full$unscanned$scope, "full")
})

test_that("the unscanned ledger is published by the public screened run", {
  params <- .reg_params(ref_sib_ids = "A1")
  ledger <- data.frame(
    family_id = "F", ref_sib_id = "A1",
    reason = "scope_screened_without_candidate_axis",
    scope = "screened", n_candidates = 0L, n_examined = NA_integer_,
    stringsAsFactors = FALSE
  )
  stub <- function(...) {
    list(
      pairs = getFromNamespace(".empty_provisional_pairs", test_pkg_name())(),
      blocks = NULL,
      unscanned = ledger
    )
  }
  screened <- testthat::with_mocked_bindings(
    .provisional_parent_pairs = stub,
    .package = test_pkg_name(),
    .reg_run(params, "screened")
  )
  expect_identical(screened$provisional_rescan_unscanned, ledger)
  expect_equal(screened$params$x_provisional_rescan_unscanned, 1L)
  # The full run keeps its own table and gains no screened-only field.
  full <- .reg_run(params, "full")
  expect_null(full$provisional_rescan_unscanned)
  expect_null(full$params$x_provisional_rescan_unscanned)
})

test_that("the public screened run records a real 0P+1O family as unscanned", {
  # The target set must come from the reference check, not from the scoring axis: a
  # 0P+1O family has no predictive column and never reaches `mode_table`, so a
  # target read from that axis alone is always empty. Both public layouts are
  # exercised here: the 0P+1O family alone, and beside a scorable 0P+3O family.
  for (layout in c("alone", "mixed")) {
    params <- .reg_params()
    params$genotype <- rbind(params$genotype, A0 = params$genotype["TEST", ])
    params$genotype["A0", 1:7] <- rep(c(0, 2), length.out = 7L)
    target <- data.frame(
      family_id = "F0", sire_id = NA_character_, dam_id = NA_character_,
      stringsAsFactors = FALSE
    )
    ref_sib <- data.frame(individual_id = "A0", family_id = "F0")
    if (layout == "alone") {
      params$parents <- target
      params$ref_sibs <- ref_sib
    } else {
      params$parents <- rbind(params$parents, target)
      params$ref_sibs <- rbind(params$ref_sibs, ref_sib)
    }
    screened <- .reg_run(params, "screened")
    family <- screened$reference_check$families
    family <- family[family$family_id == "F0", , drop = FALSE]
    expect_identical(nrow(family), 1L)
    expect_identical(family$reference_composition, "0P+1O")
    ledger <- screened$provisional_rescan_unscanned
    expect_identical(nrow(ledger), 1L)
    expect_identical(ledger$family_id, "F0")
    expect_identical(ledger$ref_sib_id, "A0")
    expect_identical(
      ledger$reason, "scope_screened_without_candidate_axis"
    )
    expect_identical(ledger$scope, "screened")
    expect_identical(ledger$n_candidates, 0L)
    expect_true(is.na(ledger$n_examined))
    expect_identical(screened$params$x_provisional_rescan_unscanned, 1L)
    expect_equal(screened$assignment$x_legal_universe, 9L)
    # Only the 0P+1O family is a rescan target. The scorable family F is
    # 0P+3O in the mixed layout and must not leave a row.
    expect_false("F" %in% ledger$family_id)
    full <- .reg_run(params, "full")
    expect_null(full$provisional_rescan_unscanned)
    expect_null(full$params$x_provisional_rescan_unscanned)
  }
})

test_that("the reference check-derived rescan targets belong to the screened account only", {
  ref_check <- list(
    families = data.frame(
      family_id = c("F0", "F1", "F2", "F3"),
      reference_composition = c("0P+1O", "0P+1O", "2P+0O", "0P+1O"),
      n_usable_parents = c(0L, 0L, 2L, 0L),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c("A0", "A1", "A2", "A3", "A3B"),
      recorded_family = c("F0", "F1", "F2", "F3", "F3"),
      stringsAsFactors = FALSE
    )
  )
  # F1 already has a scoring column, F2 has a reference check parent pair, and F3 has
  # two registered reference siblings: none of them needs a rescan target. Only F0 does.
  mode_table <- data.frame(family_id = "F1", stringsAsFactors = FALSE)
  empty <- .empty_cross_candidates()
  expect_null(.provisional_meta_targets(
    mode_table, ref_check, empty, "full"
  ))
  meta <- .provisional_meta_targets(
    mode_table, ref_check, empty, "screened"
  )
  expect_identical(meta$family_id, "F0")
  expect_identical(meta$ref_sib_id, "A0")
  # A non-empty candidate axis keeps the historical rescan set, so no target
  # is added from the reference check.
  expect_null(.provisional_meta_targets(
    mode_table, ref_check, data.frame(proposed_family_id = "X1"), "screened"
  ))
})

.empty_axis_sim <- function(n_marker = 60L, seed = 7L) {
  set.seed(seed)
  ids <- c("S1", "S2", "D1", "D2")
  genotype <- matrix(
    stats::rbinom(length(ids) * n_marker, 2L, 0.5),
    nrow = length(ids),
    dimnames = list(ids, paste0("m", seq_len(n_marker)))
  )
  child <- function(n) {
    t(vapply(seq_len(n), function(k) {
      vapply(seq_len(n_marker), function(j) {
        stats::rbinom(1L, 1L, genotype["S1", j] / 2) +
          stats::rbinom(1L, 1L, genotype["D1", j] / 2)
      }, numeric(1))
    }, numeric(n_marker)))
  }
  ref_sibs <- child(3L)
  rownames(ref_sibs) <- paste0("A", 1:3)
  tests <- child(1L)
  rownames(tests) <- "TEST"
  genotype <- rbind(genotype, ref_sibs, tests)
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = "F1", sire_id = "S1", dam_id = "D1",
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = paste0("A", 1:3), family_id = "F1",
      stringsAsFactors = FALSE
    ),
    test_ids = "TEST",
    population_af = stats::setNames(rep(0.5, n_marker), colnames(genotype))
  )
}

.empty_axis_params <- function(sim, parents, roles, backend) {
  catalog <- .build_candidate_parents(
    role_table = data.frame(sample_id = parents, role = roles),
    genotype = sim$genotype
  )
  c(sim, list(
    candidate_parents = catalog,
    error_rate = rep(0.001, ncol(sim$genotype)),
    reference_policy = "strict",
    control = list(
      min_effective_markers = 10L,
      single_parent_cluster_check = FALSE,
      cluster_self_only = FALSE
    ),
    backend = backend
  ))
}

test_that("an empty legal X universe leaves the full decision untouched", {
  # C0 = 0: the catalog holds the registered pair, so there is no legal X pair
  # at all. There is nothing the screen could omit; the screened run must not
  # dress the absence as an X search or change the decision.
  sim <- .empty_axis_sim()
  for (backend in c("R", "cpp")) {
    params <- .empty_axis_params(
      sim, c("S1", "D1"), c("SIRE", "DAM"), backend
    )
    full <- .reg_run(params, "full")
    screened <- .reg_run(params, "screened", list(
      sibswift.x_screen_top = 2L, sibswift.x_screen_slack = 0
    ))
    expect_identical(full$assignment$status, "ASSIGNED")
    expect_identical(full$assignment$assigned_family, "F1")
    expect_identical(screened$assignment$status, "ASSIGNED")
    expect_identical(screened$assignment$assigned_family, "F1")
    expect_false("x_legal_universe" %in% names(screened$assignment))
  }
})

test_that("C0 > 0 with no scored pair rejects instead of erroring", {
  # C0 = 3 (2 sires x 2 dams, minus the registered pair). The screen keeps one
  # parent per side; that pair is the registered combination, so no legal pair
  # is scored while the universe is not empty. This is Ci = 0 with C0 = 3: the
  # search must stay incomplete and refuse, not read as "no legal universe".
  sim <- .empty_axis_sim()
  for (backend in c("R", "cpp")) {
    params <- .empty_axis_params(
      sim, c("S1", "S2", "D1", "D2"),
      c("SIRE", "SIRE", "DAM", "DAM"), backend
    )
    full <- .reg_run(params, "full")
    screened <- .reg_run(params, "screened", list(
      sibswift.x_screen_top = 1L, sibswift.x_screen_slack = 0,
      sibswift.x_expand = 0L, sibswift.x_expand_rounds = 0L, sibswift.x_expand_pairs = 0
    ))
    expect_identical(full$assignment$status, "ASSIGNED")
    expect_identical(full$assignment$assigned_family, "F1")
    row <- screened$assignment
    expect_identical(row$status, "REJECT")
    expect_identical(row$assigned_family, "REJECT")
    expect_equal(row$x_legal_universe, 3L)
    expect_identical(row$x_scored_pairs, 0L)
    expect_false(row$x_search_exact)
    expect_true(row$x_search_incomplete)
    expect_false(row$x_search_certified)
    expect_identical(row$x_search_stop_reason, "no_retained_pair")
    expect_identical(screened$params$x_tests_certified, 0L)
    expect_identical(screened$params$x_tests_incomplete, 1L)
  }
})
