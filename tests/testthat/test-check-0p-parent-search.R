# ============================================================================
# test-ref_check-0p-parent-search.R — 0P+kO provisional parent search (design §6.2)
#
# 0P+kO (k >= 2) families are searched for a shared parent pair over the
# role-compatible candidate pool. The result is a read-only
# PROVISIONAL_PARENT_PAIR diagnostic: it never rewrites `parents`, never
# changes family status, and never feeds the relationship topology. k = 1 is
# not searched (a single offspring cannot separate a true parent from a close
# relative).
# ============================================================================

.zp_sim <- function(seed = 7, n_markers = 200L, n_decoy_dam = 2L,
                    n_decoy_sire = 2L) {
  set.seed(seed)
  make_child <- function(sire, dam) {
    rbinom(n_markers, 1, sire / 2) + rbinom(n_markers, 1, dam / 2)
  }
  unsampled_sire <- rbinom(n_markers, 2, 0.5)
  true_dam <- rbinom(n_markers, 2, 0.5)
  decoy_dam <- t(vapply(seq_len(n_decoy_dam), function(i) {
    rbinom(n_markers, 2, 0.5)
  }, numeric(n_markers)))
  decoy_sire <- t(vapply(seq_len(n_decoy_sire), function(i) {
    rbinom(n_markers, 2, 0.5)
  }, numeric(n_markers)))
  dam_ids <- c("D_TRUE", paste0("D_DECOY", seq_len(n_decoy_dam)))
  sire_ids <- paste0("S_DECOY", seq_len(n_decoy_sire))
  genotype <- rbind(
    true_dam,
    decoy_dam,
    decoy_sire,
    A1 = make_child(unsampled_sire, true_dam),
    A2 = make_child(unsampled_sire, true_dam),
    A3 = make_child(unsampled_sire, true_dam)
  )
  rownames(genotype) <- c(dam_ids, sire_ids, "A1", "A2", "A3")
  colnames(genotype) <- paste0("M", seq_len(n_markers))
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2", "A3"),
    family_id = "F0",
    weight = 1,
    stringsAsFactors = FALSE
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c(dam_ids, sire_ids),
      role = c(rep("DAM", length(dam_ids)), rep("SIRE", length(sire_ids))),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    ref_sibs = ref_sibs,
    catalog = catalog,
    n_dam = length(dam_ids),
    n_sire = length(sire_ids)
  )
}

.zp_check <- function(sim, ..., candidate_parents = sim$catalog) {
  suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    candidate_parents = candidate_parents,
    population_af = rep(0.5, ncol(sim$genotype)),
    error_rate = 0.05,
    ref_sib_contamination = 0.05,
    min_effective_markers = 20,
    ...
  ))
}

test_that("0P+3O finds the true dam as a provisional pair and leaves records untouched", {
  sim <- .zp_sim()
  ref_check <- .zp_check(sim)
  pairs <- ref_check$provisional_parent_pairs

  expect_identical(
    names(pairs),
    c(
      "family_id", "status", "sire_id", "dam_id",
      "best_vs_second_log_bf", "multiplicity_penalty_log_bf",
      "corrected_log_bf", "conflict_rate", "n_examined",
      "candidate_truncated"
    )
  )
  expect_identical(pairs$family_id, "F0")
  expect_identical(pairs$status, "PROVISIONAL_PARENT_PAIR")
  expect_identical(pairs$sire_id, NA_character_)
  expect_identical(pairs$dam_id, "D_TRUE")
  expect_gt(pairs$best_vs_second_log_bf, 0)
  expect_gt(pairs$corrected_log_bf, 0)
  expect_identical(pairs$n_examined, 12L)
  expect_equal(pairs$multiplicity_penalty_log_bf, log(12))
  expect_equal(
    pairs$corrected_log_bf,
    pairs$best_vs_second_log_bf - pairs$multiplicity_penalty_log_bf
  )
  expect_lte(pairs$conflict_rate, 0.05)
  expect_false(pairs$candidate_truncated)

  expect_identical(ref_check$parents$status, "NOT_APPLICABLE")
  expect_identical(ref_check$checked_parents[["F0"]]$sire_id, NA_character_)
  expect_identical(ref_check$checked_parents[["F0"]]$dam_id, NA_character_)

  without_catalog <- .zp_check(sim, candidate_parents = NULL)
  expect_identical(ref_check$parents, without_catalog$parents)
  expect_identical(ref_check$families, without_catalog$families)
  expect_identical(ref_check$ref_sibs, without_catalog$ref_sibs)
})

test_that("the multiplicity penalty grows as log(n_examined) with the candidate pool", {
  small <- .zp_check(.zp_sim())$provisional_parent_pairs
  large <- .zp_check(
    .zp_sim(n_decoy_dam = 6L, n_decoy_sire = 6L)
  )$provisional_parent_pairs

  expect_identical(small$dam_id, "D_TRUE")
  expect_identical(large$dam_id, "D_TRUE")
  expect_gt(large$n_examined, small$n_examined)
  expect_equal(small$multiplicity_penalty_log_bf, log(small$n_examined))
  expect_equal(large$multiplicity_penalty_log_bf, log(large$n_examined))
  expect_gt(
    large$multiplicity_penalty_log_bf,
    small$multiplicity_penalty_log_bf
  )
})

test_that("0P+1O is never searched and is reported INSUFFICIENT_INFORMATION", {
  sim <- .zp_sim()
  sim$ref_sibs <- sim$ref_sibs[1, , drop = FALSE]
  pairs <- .zp_check(sim)$provisional_parent_pairs

  expect_identical(pairs$family_id, "F0")
  expect_identical(pairs$status, "INSUFFICIENT_INFORMATION")
  expect_identical(pairs$sire_id, NA_character_)
  expect_identical(pairs$dam_id, NA_character_)
  expect_true(is.na(pairs$best_vs_second_log_bf))
  expect_true(is.na(pairs$corrected_log_bf))
  expect_identical(pairs$n_examined, 0L)
  expect_false(pairs$candidate_truncated)
})

test_that("a dam-only candidate pool (bpdata shape) still searches one side", {
  sim <- .zp_sim()
  dam_only <- sim$catalog[sim$catalog$role == "DAM", , drop = FALSE]
  attr(dam_only, "geno") <- attr(sim$catalog, "geno")[
    dam_only$parent_id,
    ,
    drop = FALSE
  ]
  class(dam_only) <- class(sim$catalog)
  pairs <- .zp_check(sim, candidate_parents = dam_only)$provisional_parent_pairs

  expect_identical(pairs$status, "PROVISIONAL_PARENT_PAIR")
  expect_identical(pairs$sire_id, NA_character_)
  expect_identical(pairs$dam_id, "D_TRUE")
  expect_identical(pairs$n_examined, sim$n_dam + 1L)
  expect_gt(pairs$corrected_log_bf, 0)
})

test_that("max_parent_pairs truncation is flagged and counted like the 2P path", {
  sim <- .zp_sim()
  pairs <- .zp_check(sim, max_parent_pairs = 2L)$provisional_parent_pairs

  expect_true(pairs$candidate_truncated)
  expect_identical(pairs$n_examined, 2L + sim$n_sire + sim$n_dam + 1L)
  expect_equal(pairs$multiplicity_penalty_log_bf, log(pairs$n_examined))
})

test_that("families without 0P records produce an empty provisional table", {
  set.seed(11)
  n_markers <- 100L
  sire <- rbinom(n_markers, 2, 0.5)
  dam <- rbinom(n_markers, 2, 0.5)
  make_child <- function() {
    rbinom(n_markers, 1, sire / 2) + rbinom(n_markers, 1, dam / 2)
  }
  genotype <- rbind(S1 = sire, D1 = dam, B1 = make_child(), B2 = make_child())
  colnames(genotype) <- paste0("M", seq_len(n_markers))
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = c("B1", "B2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  parents <- data.frame(
    family_id = "F1",
    sire_id = "S1",
    dam_id = "D1",
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    population_af = rep(0.5, ncol(genotype)),
    error_rate = 0.05,
    ref_sib_contamination = 0.05,
    min_effective_markers = 20
  ))
  pairs <- ref_check$provisional_parent_pairs
  expect_identical(nrow(pairs), 0L)
  expect_true(all(c(
    "family_id", "status", "sire_id", "dam_id", "best_vs_second_log_bf",
    "multiplicity_penalty_log_bf", "corrected_log_bf", "conflict_rate",
    "n_examined", "candidate_truncated"
  ) %in% names(pairs)))
})

# ---------------------------------------------------------------------------
# Assign-side annotation and the topology red line
# ---------------------------------------------------------------------------

# F0 is 0P+3O (true dam D_TRUE, sire unsampled); F1 is 2P+2O with registered
# dam D_TRUE. F0_TST shares both parents with F0's reference siblings; F1_TST is a
# registered child of F1. D_TRUE is available to the 0P search only through
# F1's registered record; F0's own record must stay parent-less.
.zp_assign_sim <- function(seed = 42, n_markers = 200L) {
  set.seed(seed)
  marker_ids <- paste0("SNP", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.1, 0.9)
  names(af) <- marker_ids
  founders <- matrix(
    stats::rbinom(4 * n_markers, 2L, af),
    nrow = 4,
    dimnames = list(c("D_TRUE", "S_REG", "U_SIRE", "U_DECOY"), marker_ids)
  )
  child <- function(sire, dam, prefix, n) {
    out <- t(vapply(seq_len(n), function(i) {
      stats::rbinom(n_markers, 1L, founders[sire, ] / 2) +
        stats::rbinom(n_markers, 1L, founders[dam, ] / 2)
    }, numeric(n_markers)))
    rownames(out) <- paste0(prefix, seq_len(n))
    colnames(out) <- marker_ids
    out
  }
  genotype <- rbind(
    founders[c("D_TRUE", "S_REG"), ],
    child("U_SIRE", "D_TRUE", "F0_ANC", 3L),
    child("S_REG", "D_TRUE", "F1_ANC", 2L),
    child("U_SIRE", "D_TRUE", "F0_TST", 2L),
    child("S_REG", "D_TRUE", "F1_TST", 1L)
  )
  storage.mode(genotype) <- "integer"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F0", "F1"),
      sire_id = c(NA_character_, "S_REG"),
      dam_id = c(NA_character_, "D_TRUE"),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c(paste0("F0_ANC", 1:3), paste0("F1_ANC", 1:2)),
      family_id = c(rep("F0", 3L), rep("F1", 2L)),
      stringsAsFactors = FALSE
    ),
    test_ids = c(paste0("F0_TST", 1:2), "F1_TST1"),
    population_af = af
  )
}

.zp_assign <- function(scenario, ...) {
  suppressMessages(sibswift_assign(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = TRUE),
    population_af = scenario$population_af,
    error_rate = 0.005,
    backend = "R",
    ...
  ))
}

test_that("reuse ON: a shared parent inferred only by the 0P search cannot exempt topology", {
  scenario <- .zp_assign_sim()
  # 0P+2O: the KD12168 composition; the latent dam posterior of F0 stays
  # diffuse enough that MHS(F1) is the strongest alternative when the
  # provisional edge is (correctly) invisible to the topology gate.
  scenario$ref_sibs <- scenario$ref_sibs[
    scenario$ref_sibs$individual_id != "F0_ANC3",
    ,
    drop = FALSE
  ]
  result <- .zp_assign(scenario, control = list(tau_relation_bf = 1e6))

  pairs <- result$reference_check$provisional_parent_pairs
  f0_pair <- pairs[pairs$family_id == "F0", , drop = FALSE]
  expect_identical(f0_pair$status, "PROVISIONAL_PARENT_PAIR")
  expect_identical(f0_pair$dam_id, "D_TRUE")
  parent_map <- result$reference_check$contract$parent_map
  expect_identical(
    parent_map$dam_id[parent_map$family_id == "F0"],
    NA_character_
  )

  rows <- result$assignment[
    result$assignment$individual_id %in% c("F0_TST1", "F0_TST2"),
    ,
    drop = FALSE
  ]
  expect_identical(nrow(rows), 2L)
  expect_true(all(rows$status == "REJECT"))
  # R3f (option B): the 0P+2O family no longer enters provisional scoring, so
  # its tests are scored only against the registered family and rejected; the
  # ref_check-side pair above is the only record of the provisional edge.
  expect_identical(result$reference_family_table$family_id, "F1")
  expect_true(all(rows$top1_family == "F1"))
  expect_true(all(grepl("half_sib_like;", rows$reject_reason, fixed = TRUE)))
  expect_true(all(rows$top_alternative_family == "F1"))
  expect_true(all(is.na(rows$shared_parent_annotation)))
})

test_that("topology exemption reads scoring parents only, never provisional pairs", {
  parent_entries <- list(
    F0 = list(
      family_id = "F0",
      sire_id = NA_character_,
      dam_id = NA_character_,
      sire_geno = NULL,
      dam_geno = NULL
    ),
    F1 = list(
      family_id = "F1",
      sire_id = "S_REG",
      dam_id = "D_TRUE",
      sire_geno = NULL,
      dam_geno = NULL
    )
  )
  mode_table <- data.frame(
    family_id = c("F0", "F1"),
    has_sire = c(FALSE, TRUE),
    has_dam = c(FALSE, TRUE),
    n_ref_sibs = c(3L, 2L),
    stringsAsFactors = FALSE
  )
  topology <- .relationship_topology(
    family_ids = c("F0", "F1"),
    mode_table = mode_table,
    parent_entries = parent_entries,
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = TRUE)
  )
  expect_false(topology$mhs_topo_exempt["F1", "F0"])
  expect_false(topology$phs_topo_exempt["F1", "F0"])
})

test_that("the provisional annotation is appended only when a typed pair exists", {
  scenario <- .zp_assign_sim()
  rejected <- .zp_assign(
    scenario,
    control = list(tau_relation_bf = 1e6)
  )$assignment
  f1_row <- rejected[rejected$individual_id == "F1_TST1", , drop = FALSE]
  expect_identical(f1_row$status, "REJECT")
  expect_true(grepl("half_sib_like;", f1_row$reject_reason, fixed = TRUE))
  expect_false(grepl(
    "provisional_parent",
    f1_row$shared_parent_annotation,
    fixed = TRUE
  ))

  assigned <- .zp_assign(scenario)$assignment
  assigned_f0 <- assigned[
    assigned$individual_id %in% c("F0_TST1", "F0_TST2"),
    ,
    drop = FALSE
  ]
  expect_true(all(assigned_f0$status == "ASSIGNED"))
  expect_false(any(grepl(
    "provisional_parent",
    assigned_f0$shared_parent_annotation,
    fixed = TRUE
  )))
})

.zp_zero_error_fixture <- function(sire_m1 = 0) {
  genotype <- rbind(
    S = c(sire_m1, 2),
    D = c(0, 2),
    A1 = c(0, 2),
    A2 = c(0, 2)
  )
  colnames(genotype) <- c("m1", "m2")
  storage.mode(genotype) <- "numeric"
  parents <- list(F0 = list(
    family_id = "F0",
    sire_id = NA_character_,
    dam_id = NA_character_,
    sire_geno = NULL,
    dam_geno = NULL
  ))
  ref_sibs <- .prepare_ref_sibs(data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F0",
    weight = 1,
    stringsAsFactors = FALSE
  ), genotype)
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("S", "D"),
      role = c("SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    catalog = catalog,
    population_af = c(0, 1),
    error_rate = c(0, 0)
  )
}

.zp_zero_error_search <- function(fixture) {
  suppressMessages(.search_0p_parents(
    genotype = fixture$genotype,
    parent_entries = fixture$parents,
    ref_sibs = fixture$ref_sibs,
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = 0,
    ref_sib_mislabel_prior = 0.05,
    max_parent_pairs = 100L,
    max_bundle_states = 4096L,
    candidate_parents = fixture$catalog
  ))
}

test_that("precompute normalizes only requested parent states at AF zero and one", {
  fixture <- .zp_zero_error_fixture()
  usage <- matrix(FALSE, nrow = 2L, ncol = 16L)
  precompute <- .bundle_precompute(
    fixture$genotype,
    fixture$population_af,
    fixture$error_rate,
    parent_index_usage = usage
  )
  expect_true(all(is.na(precompute$parent_normalizer)))

  usage[1L, 1L] <- TRUE
  usage[2L, 11L] <- TRUE
  precompute <- .bundle_precompute_usage(precompute, usage)
  expect_equal(precompute$parent_normalizer[1L, 1L], 0)
  expect_equal(precompute$parent_normalizer[2L, 11L], 0)
  expect_identical(sum(!is.na(precompute$parent_normalizer)), 2L)

  usage[1L, 14L] <- TRUE
  expect_error(
    .bundle_precompute_usage(precompute, usage),
    "Family evidence has zero probability.*BUNDLE_CACHE.*m1"
  )
})

test_that("0P search ignores unused zero-probability states but rejects used ones", {
  valid <- .zp_zero_error_fixture()
  pairs <- .zp_zero_error_search(valid)
  expect_identical(pairs$status, "PROVISIONAL_PARENT_PAIR")
  expect_identical(pairs$n_examined, 4L)
  expect_equal(pairs$best_vs_second_log_bf, 0)
  expect_equal(pairs$multiplicity_penalty_log_bf, log(4))
  expect_equal(pairs$corrected_log_bf, -log(4))

  invalid <- .zp_zero_error_fixture(sire_m1 = 1)
  expect_error(
    .zp_zero_error_search(invalid),
    "Family evidence has zero probability.*BUNDLE_CACHE.*m1"
  )
})
