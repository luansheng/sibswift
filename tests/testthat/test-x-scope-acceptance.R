testthat::skip_on_cran()
# test-x-scope-acceptance.R — design section 4.6.5, end to end.
#
# One input, two scopes. The `full` run is the reference: every binding the
# `screened` run publishes must also be published for the same (individual,
# family) by `full` (design 4.6.5.5). The remaining cases pin the pieces a
# correct implementation cannot skip: the decision-entry check refusing a
# binding it cannot prove, the C0 denominator on `bounds` rows, the retention
# band's critical expansion on the frozen top-K counterexample (design
# 4.6.5.4), sparse task sets, the layout restriction, and the sparse state
# assembler against the block absorber.
#
# The main fixture is the five-sire, six-dam scenario used by the screen and
# task tests: F1 and F2 are registered 2P+1O families, T_X1..T_X3 are children of
# three different unregistered pairs, and T_IMPOSSIBLE / T_MISS supply the
# all-impossible and all-missing rows. The legal universe is 5 x 6 minus the
# two registered pairs = 28.

.accept_child <- function(sire, dam) {
  stats::rbinom(length(sire), 1L, sire / 2) +
    stats::rbinom(length(dam), 1L, dam / 2)
}

.accept_scenario <- function(seed = 20261019L, n_markers = 400L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  sire_ids <- c("S1", "S2", "SX", "SY", "SZ")
  dam_ids <- c("D1", "D2", "DX", "DY", "DZ", "DX2")
  parent_geno <- matrix(
    stats::rbinom(length(c(sire_ids, dam_ids)) * n_markers, 2L, 0.5),
    nrow = length(c(sire_ids, dam_ids)),
    dimnames = list(c(sire_ids, dam_ids), marker_ids)
  )
  parent_geno["DX2", ] <- parent_geno["DX", ]
  parent_geno[, seq_len(10L)] <- 0
  test_geno <- rbind(
    T_X1 = .accept_child(parent_geno["SX", ], parent_geno["DX", ]),
    T_X2 = .accept_child(parent_geno["SY", ], parent_geno["DY", ]),
    T_X3 = .accept_child(parent_geno["SZ", ], parent_geno["DZ", ]),
    T_F1 = .accept_child(parent_geno["S1", ], parent_geno["D1", ]),
    T_IMPOSSIBLE = rep(1, n_markers),
    T_MISS = rep(NA_real_, n_markers)
  )
  ref_sib_geno <- rbind(
    A1 = .accept_child(parent_geno["S1", ], parent_geno["D1", ]),
    A2 = .accept_child(parent_geno["S2", ], parent_geno["D2", ])
  )
  list(
    key = "main",
    genotype = rbind(parent_geno, test_geno, ref_sib_geno),
    parents = data.frame(
      family_id = c("F1", "F2"), sire_id = c("S1", "S2"),
      dam_id = c("D1", "D2"), stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c("A1", "A2"), family_id = c("F1", "F2"),
      stringsAsFactors = FALSE
    ),
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    test_ids = c("T_X1", "T_X2", "T_X3", "T_F1", "T_IMPOSSIBLE", "T_MISS"),
    population_af = rep(0.5, n_markers),
    error_rate = 0.001,
    min_effective_markers = 50L,
    family_prior = c(F1 = 0.45, F2 = 0.45),
    unknown_prior = 0.1
  )
}

# The frozen top-K counterexample of design 4.6.5.4: 1000 markers, AF = 0.49,
# error rate 0.001, a true sire that is 0 at every marker, a true dam that is
# 2, an offspring that is 1, and twelve heterozygous interferers that are 1.
# The true sire's single-parent PO score is -19.7442189 and ranks 13th; the
# twelve interferers tie at 0.3992797. One registered 2P+1O family supplies
# the business side, so the legal universe is 14 x 2 minus that pair = 27.
.accept_topk_scenario <- function(seed = 20261020L, n_markers = 1000L) {
  ids <- c(
    "TRUE_SIRE", "TRUE_DAM", paste0("INTERF_", seq_len(12L)), "OFFSPRING"
  )
  core <- matrix(
    NA_real_,
    nrow = length(ids), ncol = n_markers,
    dimnames = list(ids, paste0("m", seq_len(n_markers)))
  )
  core["TRUE_SIRE", ] <- 0
  core["TRUE_DAM", ] <- 2
  core[paste0("INTERF_", seq_len(12L)), ] <- 1
  core["OFFSPRING", ] <- 1
  set.seed(seed)
  genotype <- rbind(
    core,
    DUMMY_S = stats::rbinom(n_markers, 2L, 0.49),
    DUMMY_D = stats::rbinom(n_markers, 2L, 0.49),
    A_DUMMY = stats::rbinom(n_markers, 2L, 0.49)
  )
  list(
    key = "topk",
    genotype = genotype,
    parents = data.frame(
      family_id = "F_DUMMY", sire_id = "DUMMY_S", dam_id = "DUMMY_D",
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = "A_DUMMY", family_id = "F_DUMMY",
      stringsAsFactors = FALSE
    ),
    sire_ids = c("TRUE_SIRE", paste0("INTERF_", seq_len(12L))),
    dam_ids = "TRUE_DAM",
    test_ids = "OFFSPRING",
    population_af = rep(0.49, n_markers),
    error_rate = 0.001,
    min_effective_markers = 50L,
    family_prior = NULL,
    unknown_prior = NULL
  )
}

.accept_catalog <- function(scenario) {
  role_table <- data.frame(
    sample_id = c(scenario$sire_ids, scenario$dam_ids),
    role = rep(
      c("SIRE", "DAM"),
      c(length(scenario$sire_ids), length(scenario$dam_ids))
    ),
    stringsAsFactors = FALSE
  )
  .build_candidate_parents(
    role_table = role_table,
    genotype = scenario$genotype
  )
}

.accept_cache <- new.env(parent = emptyenv())

# The screened options are set explicitly on every call, including the NULLs,
# so a setting left behind by another test cannot leak into a comparison.
.accept_run <- function(scenario, scope = "screened", settings = list(),
                        backend = "cpp", correction = "log_n",
                        n_cores = 1L) {
  key <- paste(
    scenario$key,
    if (is.null(scope)) "<default>" else scope,
    paste(deparse(settings), collapse = ""),
    backend,
    correction,
    n_cores,
    sep = "\r"
  )
  if (exists(key, envir = .accept_cache, inherits = FALSE)) {
    return(get(key, envir = .accept_cache, inherits = FALSE))
  }
  option_set <- list(
    sibswift.x_scope = scope,
    sibswift.x_screen_top = NULL,
    sibswift.x_screen_slack = NULL,
    sibswift.x_screen_batch = NULL,
    sibswift.x_expand = NULL,
    sibswift.x_expand_rounds = NULL,
    sibswift.x_expand_pairs = NULL
  )
  for (name in names(settings)) {
    option_set[name] <- list(settings[[name]])
  }
  catalog <- .accept_catalog(scenario)
  result <- withr::with_options(option_set, {
    suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                       ref_sibs, test_ids = scenario$test_ids, candidate_parents = catalog,
                     population_af = scenario$population_af, error_rate = scenario$error_rate,
                     family_prior = scenario$family_prior, unknown_prior = scenario$unknown_prior,
                     backend = backend, n_cores = n_cores, control = list(min_effective_markers = scenario$
                       min_effective_markers, store_full_matrices = FALSE,
                     cross_multiplicity_correction = correction)))
  })
  assign(key, result, envir = .accept_cache)
  result
}

# The published binding set S = {(individual, family): status == "ASSIGNED"}.
# Counting ASSIGNED rows is not enough: the red line compares families.
.accept_bindings <- function(result) {
  assignment <- result$assignment
  keep <- assignment$status == "ASSIGNED"
  data.frame(
    individual_id = as.character(assignment$individual_id[keep]),
    family = as.character(assignment$assigned_family[keep]),
    stringsAsFactors = FALSE
  )
}

.accept_ledger <- function(full, screened) {
  keys <- function(bindings) {
    paste(bindings$individual_id, bindings$family, sep = "\r")
  }
  reference <- .accept_bindings(full)
  candidate <- .accept_bindings(screened)
  list(
    screened_only = candidate[!(keys(candidate) %in% keys(reference)), , drop = FALSE],
    full_only = reference[!(keys(reference) %in% keys(candidate)), , drop = FALSE]
  )
}

.accept_columns <- function() {
  c(
    "x_scope", "x_scope_rule_version", "x_search_scanned",
    "x_search_certified", "x_search_top1_proven", "x_search_exact",
    "x_search_incomplete", "x_search_pair_gap_incomplete",
    "x_search_stop_reason", "x_search_blocked",
    "x_search_pool_blocked", "x_legal_universe", "x_scored_pairs",
    "x_retained_sire", "x_retained_dam", "x_screen_marker_rule",
    "x_screen_markers", "x_screen_top", "x_screen_slack",
    "x_omitted_upper_log_bf", "x_pair_gap_lower_log_bf",
    "x_pair_gap_corrected_lower_log_bf", "x_pair_gap_status"
  )
}

.accept_tight <- function() {
  list(
    sibswift.x_screen_top = 1L,
    sibswift.x_screen_slack = 0,
    sibswift.x_expand = 0L,
    sibswift.x_expand_rounds = 0L
  )
}

test_that("the scope switch defaults to full and changes nothing", {
  scenario <- .accept_scenario()
  default <- .accept_run(scenario, scope = NULL)
  explicit <- .accept_run(scenario, scope = "full")
  expect_identical(default$assignment, explicit$assignment)
  expect_false(any(grepl("^x_", colnames(default$assignment))))
  expect_null(default$params$cross_scope)
  expect_null(default$params$x_legal_universe)
  expect_null(default$params$x_tests_certified)
})

test_that("screened publishes only bindings that full also publishes", {
  scenario <- .accept_scenario()
  full <- .accept_run(scenario, "full")
  screened <- .accept_run(scenario, "screened")
  ledger <- .accept_ledger(full, screened)
  # S_screened is a subset of S_full, and on this clean fixture it is equal.
  expect_equal(nrow(ledger$screened_only), 0L)
  expect_equal(nrow(ledger$full_only), 0L)
  assignment <- screened$assignment
  expect_identical(screened$params$cross_scope, "screened")
  expect_equal(screened$params$n_mating_candidates_examined, 28)
  expect_equal(screened$params$x_legal_universe, 28)
  # A posterior over the retained pairs would be a local quantity wearing a
  # global label (design 4.6.5.3), so it is not formed at all.
  expect_false(isTRUE(screened$params$cross_posterior_enabled))
  expect_equal(screened$params$cross_posterior_bytes, 0)
  expect_true(all(.accept_columns() %in% colnames(assignment)))
  expect_true(all(assignment$x_scope == "screened"))
  expect_true(all(assignment$x_legal_universe == 28))
  expect_true(all(assignment$x_scored_pairs <= assignment$x_legal_universe))
  # The true-X detection ledger: an X node never becomes ASSIGNED, so its
  # diagnostic top-1 and the named parent pair are what must survive the
  # narrower scan. These three individuals really are children of the named
  # unregistered pairs, so the ledger is checked against that truth as well as
  # against the full run.
  truth <- list(
    T_X1 = c("SX", "DX"),
    T_X2 = c("SY", "DY"),
    T_X3 = c("SZ", "DZ")
  )
  for (individual in names(truth)) {
    picked <- assignment[assignment$individual_id == individual, , drop = FALSE]
    reference <- full$assignment[
      full$assignment$individual_id == individual, ,
      drop = FALSE
    ]
    expect_identical(picked$top1_family, reference$top1_family)
    expect_identical(picked$cross_sire_id, reference$cross_sire_id)
    expect_identical(picked$cross_dam_id, reference$cross_dam_id)
    expect_identical(picked$assigned_family, reference$assigned_family)
    expect_identical(picked$cross_sire_id, truth[[individual]][[1L]])
    expect_identical(picked$cross_dam_id, truth[[individual]][[2L]])
  }
  f1 <- assignment[assignment$individual_id == "T_F1", , drop = FALSE]
  expect_identical(f1$status, "ASSIGNED")
  expect_identical(f1$assigned_family, "F1")
})

test_that("the entry check refuses a binding the omission bound cannot prove", {
  scenario <- .accept_scenario()
  full <- .accept_run(scenario, "full")
  tight <- .accept_run(scenario, "screened", .accept_tight())
  row <- tight$assignment[
    tight$assignment$individual_id == "T_F1", ,
    drop = FALSE
  ]
  # The screen kept one sire and one dam, and with expansion off the omitted
  # combinations are never scored. The bound cannot prove the top pair, so the
  # family binding is refused before it is published.
  expect_identical(row$status, "REJECT")
  expect_identical(row$assigned_family, "REJECT")
  expect_true(grepl("x_search_incomplete", row$reject_reason, fixed = TRUE))
  expect_false(row$x_search_certified)
  expect_true(row$x_search_incomplete)
  expect_true(row$x_search_blocked)
  expect_equal(row$x_scored_pairs, 0L)
  expect_equal(row$x_legal_universe, 28)
  reference <- full$assignment[
    full$assignment$individual_id == "T_F1", ,
    drop = FALSE
  ]
  expect_identical(reference$status, "ASSIGNED")
  expect_identical(reference$assigned_family, "F1")
  # The loss ledger names exactly the binding the refusal removed; nothing new
  # appears on the screened side.
  ledger <- .accept_ledger(full, tight)
  expect_equal(nrow(ledger$screened_only), 0L)
  expect_equal(ledger$full_only$individual_id, "T_F1")
})

test_that("coverage and pair-gap certification are reported apart", {
  scenario <- .accept_scenario()
  tight <- .accept_run(scenario, "screened", .accept_tight())
  assignment <- tight$assignment
  # Coverage needs an exact scan. A top-1 proof resting on the omission bound
  # is not enough: the bound ranks expansion work, it does not certify the
  # search.
  covered <- assignment$x_legal_universe == 0 | assignment$x_search_exact
  # `x_search_incomplete` is the coverage flag only. An exact scan is covered
  # even when every X score is non-finite (T_MISS): nothing was omitted.
  expect_identical(assignment$x_search_incomplete, !covered)
  # Exact-only certification makes the retained pair-gap flag FALSE everywhere;
  # it stays in the schema so an earlier reader does not lose the column.
  expect_false(any(assignment$x_search_pair_gap_incomplete))
  counts <- tight$params
  expect_equal(
    counts$x_tests_certified + counts$x_tests_incomplete +
      counts$x_tests_pair_gap_incomplete,
    nrow(assignment)
  )
  expect_false(any(assignment$x_search_certified & assignment$x_search_incomplete))
  # A rejected X row always carries a reason token; a bare ";" is not a reason.
  expect_false(any(trimws(assignment$reject_reason) == ";"))
  expect_false(any(is.na(assignment$x_search_pair_gap_incomplete)))
})

test_that("screened matches itself across worker counts", {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  scenario <- .accept_scenario()
  serial <- .accept_run(scenario, "screened")
  lanes <- .accept_run(scenario, "screened", n_cores = 2L)
  # The lane count is a run-record field; the published assignment and every
  # screened count must not depend on it.
  expect_identical(lanes$assignment, serial$assignment)
  expect_equal(lanes$params$x_tests_certified, serial$params$x_tests_certified)
  expect_equal(lanes$params$x_tests_incomplete, serial$params$x_tests_incomplete)
  expect_equal(
    lanes$params$x_tests_pair_gap_incomplete,
    serial$params$x_tests_pair_gap_incomplete
  )
  expect_identical(lanes$params$cross_scope, "screened")
})

test_that("correction = none publishes zero penalty everywhere", {
  scenario <- .accept_scenario()
  none <- .accept_run(scenario, "screened", correction = "none")
  assignment <- none$assignment
  exact <- assignment[
    assignment$x_pair_gap_status == "exact" &
      is.finite(assignment$pair_gap_log_bf), ,
    drop = FALSE
  ]
  expect_gt(nrow(exact), 0L)
  # The certificate's corrected bound and the published pair gap both use the
  # chosen penalty; under "none" they are the uncorrected values.
  expect_equal(
    exact$x_pair_gap_corrected_lower_log_bf,
    exact$x_pair_gap_lower_log_bf
  )
  expect_equal(exact$pair_gap_corrected_log_bf, exact$pair_gap_log_bf)
  # The denominator is still the legal universe, not the scored pair count.
  expect_true(all(exact$x_legal_universe == 28))
  corrected <- .accept_run(scenario, "screened")
  exact_corrected <- corrected$assignment[
    corrected$assignment$x_pair_gap_status == "exact" &
      is.finite(corrected$assignment$pair_gap_log_bf), ,
    drop = FALSE
  ]
  expect_equal(
    exact_corrected$x_pair_gap_corrected_lower_log_bf,
    exact_corrected$x_pair_gap_lower_log_bf - log(28)
  )
})

test_that("the multiplicity denominator is C0, not the scored pair count", {
  scenario <- .accept_scenario()
  tight <- .accept_run(scenario, "screened", .accept_tight())
  assignment <- tight$assignment
  bounds <- assignment[
    assignment$x_pair_gap_status == "bounds" &
      is.finite(assignment$x_pair_gap_lower_log_bf), ,
    drop = FALSE
  ]
  expect_gt(nrow(bounds), 0L)
  # Every one of these rows scored fewer pairs than the universe; using the
  # scored count as the denominator would understate the penalty.
  expect_true(all(bounds$x_scored_pairs < bounds$x_legal_universe))
  penalty <- bounds$x_pair_gap_lower_log_bf -
    bounds$x_pair_gap_corrected_lower_log_bf
  expect_equal(penalty, log(bounds$x_legal_universe))
  expect_false(isTRUE(all.equal(penalty, log(bounds$x_scored_pairs))))
  expect_equal(tight$params$n_mating_candidates_examined, 28)
})

test_that("a fixed top-K cut cannot stand in for the screened scan", {
  scenario <- .accept_topk_scenario()
  screened <- .accept_run(scenario, "screened")
  row <- screened$assignment
  # The twelve interferers tie for first; the true sire ranks 13th and is
  # outside the top-10 band. Only the omission check's expansion brings its
  # pair back, and that pair (log BF 691.044496) beats every interferer pair
  # (0.419635). A fixed top-K with no expansion would publish an interferer
  # pair here.
  expect_equal(row$x_retained_sire, 13L)
  expect_lt(row$x_retained_sire, 14L)
  expect_gte(screened$params$x_pairs_expanded, 1L)
  expect_gte(screened$params$x_expansion_rounds, 1L)
  expect_identical(row$top1_family, "VIRTUAL:TRUE_SIRExTRUE_DAM")
  expect_identical(row$cross_sire_id, "TRUE_SIRE")
  expect_identical(row$cross_dam_id, "TRUE_DAM")
  expect_true(row$x_search_certified)
  expect_true(row$x_search_exact)
  expect_false(row$x_search_blocked)
  expect_equal(row$x_scored_pairs, row$x_legal_universe)
})

test_that("the screened task set is sparse, not the dense product", {
  scenario <- .accept_scenario()
  tight <- .accept_run(scenario, "screened", .accept_tight())
  assignment <- tight$assignment
  expect_true(all(assignment$x_scored_pairs <= assignment$x_legal_universe))
  # The retained pairs are a strict subset of the universe on this run. A
  # dense union of the retained parents would score the whole product.
  expect_lt(sum(assignment$x_scored_pairs), sum(assignment$x_legal_universe))
  expect_equal(tight$params$x_scored_pairs_max, max(assignment$x_scored_pairs))
})

test_that("the registered-gap field is empty unless the scan was exact", {
  scenario <- .accept_scenario()
  tight <- .accept_run(scenario, "screened", .accept_tight())
  assignment <- tight$assignment
  bounds <- assignment[assignment$x_pair_gap_status == "bounds", , drop = FALSE]
  expect_gt(nrow(bounds), 0L)
  # A lower gap is a bound, not an exact difference: it may not be published
  # in the field the registered-gap decision reads.
  expect_true(all(is.na(bounds$pair_gap_log_bf)))
  expect_true(all(is.na(bounds$pair_gap_corrected_log_bf)))
  exact <- assignment[
    assignment$x_pair_gap_status == "exact" &
      is.finite(assignment$x_pair_gap_lower_log_bf), ,
    drop = FALSE
  ]
  expect_gt(nrow(exact), 0L)
  expect_true(all(is.finite(exact$pair_gap_log_bf)))
  expect_equal(
    exact$pair_gap_corrected_log_bf,
    exact$pair_gap_log_bf - log(exact$x_legal_universe)
  )
})

test_that("screened refuses a layout that assembles the full rectangle", {
  scenario <- .accept_scenario()
  catalog <- .accept_catalog(scenario)
  expect_error(
    withr::with_options(list(sibswift.x_scope = "screened"), {
      suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                         ref_sibs, test_ids = scenario$test_ids, candidate_parents = catalog,
                       population_af = scenario$population_af, error_rate = scenario$error_rate,
                       family_prior = scenario$family_prior, unknown_prior = scenario$unknown_prior,
                       backend = "cpp", control = list(min_effective_markers = scenario$
                         min_effective_markers, store_full_matrices = TRUE)))
    }),
    "bounded cross layout",
    fixed = TRUE
  )
})

# --- the sparse state assembler against the block absorber ------------------

.accept_state_scored <- function() {
  data.frame(
    test_id = c("T2", "T1", "T3", "T1", "T2", "T1", "T3", "T2", "T1", "T2"),
    proposed_family_id = c(
      "X2", "X1", "X4", "X3", "X1", "X2", "X2", "X3", "X4", "X4"
    ),
    log_bf = c(1.5, 0.5, -Inf, 0.5, NA, 0.5, 3, 2.25, 2.0, Inf),
    loglik = c(-10, -9, -8, -7, -6, -5, -4, -3, -2, -1),
    paternal_half_sib_loglik = c(0, -1, NA, -2, -3, -4, -5, -6, -7, -8),
    maternal_half_sib_loglik = c(-8, -7, -6, -5, NA, -3, -2, -1, 0, -9),
    effective = c(100L, 100L, 90L, 80L, 70L, 60L, 50L, 40L, 30L, 20L),
    relationship_effective = c(50L, 49L, 48L, 47L, 46L, 45L, 44L, 43L, 42L, 41L),
    conflict = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
    conflict_effective = c(10L, 9L, 8L, 7L, 6L, 5L, 4L, 3L, 2L, 1L),
    stringsAsFactors = FALSE
  )
}

.accept_state_block <- function(scored, test_ids, x_ids, columns) {
  ids <- x_ids[columns]
  cell <- match(
    paste(
      rep(test_ids, times = length(ids)),
      rep(ids, each = length(test_ids))
    ),
    paste(scored$test_id, scored$proposed_family_id)
  )
  column <- function(field) {
    matrix(
      scored[[field]][cell],
      nrow = length(test_ids),
      dimnames = list(test_ids, ids)
    )
  }
  list(
    log_bf = column("log_bf"),
    loglik = column("loglik"),
    paternal_half_sib_loglik = column("paternal_half_sib_loglik"),
    maternal_half_sib_loglik = column("maternal_half_sib_loglik"),
    effective = column("effective"),
    relationship_effective = column("relationship_effective"),
    conflict = column("conflict"),
    conflict_effective = column("conflict_effective")
  )
}

.accept_state_reference <- function(scored, test_ids, x_ids, top_k, groups,
                                    split = 3L) {
  state <- .cross_state_new(test_ids, x_ids, top_k, groups = groups)
  blocks <- list(
    list(index = seq_len(split)),
    list(index = seq_len(length(x_ids) - split) + split)
  )
  for (block in blocks) {
    state <- .cross_state_absorb(
      state,
      block$index,
      x_ids[block$index],
      .accept_state_block(scored, test_ids, x_ids, block$index)
    )
  }
  .cross_state_finish(state)
}

# The block absorber records which candidate supplied a non-finite extremum;
# those labels are arbitrary and no consumer reads them (it compares values
# with `>` and ranks with `max.col`). Names on vectors are equally invisible.
# The comparison therefore drops exactly those two inert differences and
# compares every numeric field as produced.
.accept_state_canonical <- function(state) {
  drop_inert <- function(index, value) {
    index[!is.finite(value)] <- NA_integer_
    index
  }
  state$second_candidate <- drop_inert(state$second_candidate, state$second)
  state$phs_candidate <- drop_inert(state$phs_candidate, state$phs_max)
  state$mhs_candidate <- drop_inert(state$mhs_candidate, state$mhs_max)
  state$fs_candidate <- drop_inert(state$fs_candidate, state$fs_max)
  state$fs_second_candidate <- drop_inert(
    state$fs_second_candidate, state$fs_second
  )
  state$groups <- lapply(state$groups, function(group) {
    group$fs1_index <- drop_inert(group$fs1_index, group$fs1)
    group$fs2_index <- drop_inert(group$fs2_index, group$fs2)
    group$hs1_index <- drop_inert(group$hs1_index, group$hs1)
    group$hs2_index <- drop_inert(group$hs2_index, group$hs2)
    group
  })
  strip <- function(value) {
    if (is.list(value)) {
      return(lapply(value, strip))
    }
    if (is.atomic(value)) {
      return(unname(value))
    }
    value
  }
  strip(state)
}

test_that("the sparse state assembler reproduces the block absorber", {
  test_ids <- c("T1", "T2", "T3")
  x_ids <- c("X1", "X2", "X3", "X4")
  groups <- list(list(role = "sire", parent_id = "S1", x_index = c(1L, 3L)))
  scored <- .accept_state_scored()
  assembled <- .x_state_from_scored(
    test_ids, x_ids, 2L, scored, groups = groups
  )
  reference <- .accept_state_reference(scored, test_ids, x_ids, 2L, groups)
  expect_identical(
    .accept_state_canonical(assembled),
    .accept_state_canonical(reference)
  )
})
