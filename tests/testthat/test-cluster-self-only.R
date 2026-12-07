testthat::skip_on_cran()
# test-cluster-self-only.R — CLUSTER_SELF_ONLY tier (design §6.4, 2026-08-01)
#
# The tier is a conservative post-Static increment for frozen single-reference-sibling
# (`0P+1O`, INSUFFICIENT_INFORMATION) families: the reference check-safe reference sibling must
# form a complete-link full-sib cluster with >= 5 REJECT tests (insurance 1,
# scored by the reference check's formal relationship oracle), no ready/provisional
# registered family may claim any cluster member under the formal per-cell
# gates (insurance 2), and indirect parentage evidence must not contradict
# the cluster (insurance 3). It is a pure increment: only some REJECT rows
# are converted, and `cluster_self_only = FALSE` restores the pre-tier
# pipeline bit-for-bit.

.cso_child <- function(sire, dam, n, prefix, marker_ids) {
  if (n == 0L) {
    return(matrix(
      numeric(0),
      nrow = 0L,
      ncol = length(marker_ids),
      dimnames = list(character(0), marker_ids)
    ))
  }
  out <- t(vapply(seq_len(n), function(i) {
    stats::rbinom(length(marker_ids), 1L, sire / 2) +
      stats::rbinom(length(marker_ids), 1L, dam / 2)
  }, numeric(length(marker_ids))))
  rownames(out) <- paste0(prefix, seq_len(n))
  colnames(out) <- marker_ids
  out
}

# Base scenario: F1 is a ready 2P family (3 reference siblings + 3 tests); F0 is the
# target 0P+1O family whose recorded parents are NA (unsampled); its reference sibling
# plus `n_f0_tests` full-sib tests are true offspring of the unsampled pair
# S0 x D0. `n_extra_tests` unrelated tests (offspring of S2 x D2) join the
# REJECT pool without full-sib evidence to the F0 reference sibling.
.cso_sim <- function(seed = 11, n_markers = 300L, n_f0_tests = 6L,
                     n_extra_tests = 2L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("S0", "D0", "S1", "D1", "S2", "D2")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  genotype <- rbind(
    founders[c("S1", "D1"), ],
    .cso_child(founders["S1", ], founders["D1", ], 3L, "A_F1_", marker_ids),
    .cso_child(founders["S1", ], founders["D1", ], 3L, "T_F1_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 1L, "A_F0_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], n_f0_tests, "T_F0_", marker_ids),
    .cso_child(founders["S2", ], founders["D2", ], n_extra_tests, "T_X_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F0", "F1"),
    sire_id = c(NA_character_, "S1"),
    dam_id = c(NA_character_, "D1"),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c(paste0("A_F1_", 1:3), "A_F0_1"),
    family_id = c(rep("F1", 3L), "F0"),
    weight = 1,
    stringsAsFactors = FALSE
  )
  test_ids <- c(
    paste0("T_F1_", 1:3),
    if (n_f0_tests > 0L) paste0("T_F0_", seq_len(n_f0_tests)),
    if (n_extra_tests > 0L) paste0("T_X_", seq_len(n_extra_tests))
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    population_af = af
  )
}

.cso_check <- function(sim) {
  suppressMessages(check_reference_records(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    population_af = sim$population_af,
    error_rate = 0.02,
    ref_sib_contamination = 0.02,
    min_effective_markers = 20L
  ))
}

.cso_assign <- function(sim, ref_check, ..., cluster_self_only = TRUE,
                        control = list()) {
  control <- utils::modifyList(
    list(ref_sib_contamination = 0.02, min_effective_markers = 20L,
         cluster_self_only = cluster_self_only),
    control
  )
  suppressMessages(assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
                     ref_sibs, test_ids = sim$test_ids, reference_check = ref_check,
                   population_af = sim$population_af, error_rate = 0.02, backend = "R", ...,
                   control = control))
}

# Competition scenario: F2 and F3 both register the F0 cluster's true parent
# pair (S0, D0) with three reference siblings each, so they are assignment-ready but
# mutually non-identifiable; the F0 reference sibling keeps only 100 informative markers
# so the reference check leaves it INSUFFICIENT_INFORMATION instead of relocating it.
.cso_compete_sim <- function(seed = 23, n_markers = 300L, ref_sib_keep = 100L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("S0", "D0", "S1", "D1")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  ref_sib_f0 <- .cso_child(founders["S0", ], founders["D0", ], 1L, "A_F0_", marker_ids)
  set.seed(99)
  ref_sib_f0[1, -sort(sample(seq_len(n_markers), ref_sib_keep))] <- NA_real_
  genotype <- rbind(
    founders[c("S0", "D0", "S1", "D1"), ],
    .cso_child(founders["S1", ], founders["D1", ], 3L, "A_F1_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 3L, "A_F2_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 3L, "A_F3_", marker_ids),
    ref_sib_f0,
    .cso_child(founders["S0", ], founders["D0", ], 6L, "T_F0_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F0", "F1", "F2", "F3"),
    sire_id = c(NA_character_, "S1", "S0", "S0"),
    dam_id = c(NA_character_, "D1", "D0", "D0"),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c(
      paste0("A_F1_", 1:3),
      paste0("A_F2_", 1:3),
      paste0("A_F3_", 1:3),
      "A_F0_1"
    ),
    family_id = c(rep("F1", 3L), rep("F2", 3L), rep("F3", 3L), "F0"),
    weight = 1,
    stringsAsFactors = FALSE
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = paste0("T_F0_", 1:6),
    population_af = af
  )
}

test_that("label_evidence_scope columns exist, align, and keep a stable value set", {
  sim <- .cso_sim()
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  asgn <- result$assignment

  expect_true("label_evidence_scope" %in% names(asgn))
  expect_true("no_indirect_parentage_evidence" %in% names(asgn))
  expect_length(asgn$label_evidence_scope, nrow(asgn))
  expect_length(asgn$no_indirect_parentage_evidence, nrow(asgn))
  allowed <- c(
    "WITHIN_REFERENCE_BUNDLE",
    "EXTERNAL_PARENT_TRUST",
    "REGISTERED_RECORD_ONLY",
    "NONE",
    "CLUSTER_SELF_ONLY"
  )
  expect_true(all(asgn$label_evidence_scope %in% allowed | is.na(asgn$label_evidence_scope)))
  expect_true(is.logical(asgn$no_indirect_parentage_evidence))
  assigned <- asgn$status == "ASSIGNED"
  expect_true(all(!is.na(asgn$label_evidence_scope[assigned])))
  expect_true(all(is.na(asgn$label_evidence_scope[!assigned])))
  tier <- asgn$label_evidence_scope == "CLUSTER_SELF_ONLY"
  tier[is.na(tier)] <- FALSE
  expect_true(all(asgn$no_indirect_parentage_evidence[tier] %in% c(TRUE, FALSE)))
  expect_true(all(is.na(asgn$no_indirect_parentage_evidence[!tier])))
  ordinary <- assigned & !tier
  expect_identical(
    sort(unique(asgn$label_evidence_scope[ordinary])),
    "WITHIN_REFERENCE_BUNDLE"
  )
})

test_that("a 0P+1O family with a >=5-test full-sib cluster gets CLUSTER_SELF_ONLY", {
  sim <- .cso_sim()
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  asgn <- result$assignment
  tier_rows <- asgn[asgn$individual_id %in% paste0("T_F0_", 1:6), ]

  expect_true(all(tier_rows$status == "ASSIGNED"))
  expect_true(all(tier_rows$assigned_family == "F0"))
  expect_true(all(tier_rows$label_evidence_scope == "CLUSTER_SELF_ONLY"))
  expect_true(all(tier_rows$no_indirect_parentage_evidence %in% TRUE))
  expect_true(all(tier_rows$reject_reason == ""))

  ordinary <- asgn[asgn$individual_id %in% paste0("T_F1_", 1:3), ]
  expect_true(all(ordinary$status == "ASSIGNED"))
  expect_true(all(ordinary$assigned_family == "F1"))
  expect_true(all(ordinary$label_evidence_scope == "WITHIN_REFERENCE_BUNDLE"))

  unrelated <- asgn[asgn$individual_id %in% paste0("T_X_", 1:2), ]
  expect_true(all(unrelated$status == "REJECT"))

  diagnostics <- result$cluster_self_only
  expect_true(diagnostics$enabled)
  expect_identical(diagnostics$n_target_families, 1L)
  expect_identical(diagnostics$n_assigned, 6L)
  family_row <- diagnostics$families
  expect_identical(nrow(family_row), 1L)
  expect_identical(family_row$family_id, "F0")
  expect_identical(family_row$ref_sib_id, "A_F0_1")
  expect_identical(family_row$n_ref_sib_consistent, 6L)
  expect_identical(family_row$n_cluster_tests, 6L)
  expect_true(is.na(family_row$competing_families))
  expect_identical(family_row$indirect_parentage, "NOT_AVAILABLE")
  expect_identical(family_row$outcome, "ASSIGNED")
  expect_true(is.finite(family_row$cluster_gap_log_bf))
  expect_true(is.finite(family_row$min_member_cavity_log_bf))
  expect_true(is.finite(family_row$min_member_cavity_fs_vs_hs_log_bf))
  expect_gte(family_row$cluster_gap_log_bf, log(100))
  expect_gte(family_row$min_member_cavity_log_bf, log(100))
  expect_gte(family_row$min_member_cavity_fs_vs_hs_log_bf, log(100))
  expect_identical(nrow(diagnostics$members), 6L)
  expect_true(all(nzchar(diagnostics$members$original_reject_reason)))
  expect_true(isTRUE(result$params$cluster_self_only))
})

test_that("a cluster smaller than cluster_min_tests is not assigned", {
  sim <- .cso_sim(n_f0_tests = 2L, n_extra_tests = 0L)
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  asgn <- result$assignment

  tier_rows <- asgn[asgn$individual_id %in% paste0("T_F0_", 1:2), ]
  expect_true(all(tier_rows$status == "REJECT"))
  expect_true(all(is.na(tier_rows$label_evidence_scope)))
  diagnostics <- result$cluster_self_only
  expect_identical(diagnostics$n_assigned, 0L)
  expect_identical(diagnostics$families$outcome, "CLUSTER_TOO_SMALL")
  expect_identical(diagnostics$families$n_ref_sib_consistent, 2L)

  sim4 <- .cso_sim(n_f0_tests = 4L, n_extra_tests = 0L)
  check4 <- .cso_check(sim4)
  result_strict <- .cso_assign(sim4, check4, control = list(cluster_min_tests = 5L))
  expect_identical(result_strict$cluster_self_only$families$outcome, "CLUSTER_TOO_SMALL")
  result_default <- .cso_assign(sim4, check4)
  expect_identical(result_default$cluster_self_only$n_assigned, 4L)
})

test_that("registered competitors claiming the cluster block the tier and are listed", {
  sim <- .cso_compete_sim()
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  asgn <- result$assignment

  tier_rows <- asgn[asgn$individual_id %in% paste0("T_F0_", 1:6), ]
  expect_true(all(tier_rows$status == "REJECT"))
  expect_true(all(is.na(tier_rows$label_evidence_scope)))
  diagnostics <- result$cluster_self_only
  expect_identical(diagnostics$n_assigned, 0L)
  family_row <- diagnostics$families
  expect_identical(nrow(family_row), 1L)
  expect_identical(family_row$n_cluster_tests, 6L)
  expect_identical(family_row$outcome, "COMPETING_FAMILY")
  competitors <- strsplit(family_row$competing_families, "|", fixed = TRUE)[[1L]]
  expect_true(all(c("F2", "F3") %in% competitors))
  expect_identical(family_row$indirect_parentage, "NOT_EVALUATED")
})

test_that("indirect parentage check passes, contradicts, or reports unavailable", {
  indirect <- getFromNamespace(".cso_indirect_parentage", test_pkg_name())
  set.seed(31)
  n_markers <- 300L
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("S0", "D0", "D1", "S2")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  cluster <- rbind(
    .cso_child(founders["S0", ], founders["D0", ], 1L, "A_F0_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 2L, "T_F0_", marker_ids)
  )
  half_sib <- .cso_child(founders["S0", ], founders["D1", ], 1L, "A_F1_", marker_ids)
  unrelated <- .cso_child(founders["S2", ], founders["D1", ], 1L, "A_F2_", marker_ids)
  genotype <- rbind(founders, cluster, half_sib, unrelated)
  storage.mode(genotype) <- "numeric"
  parent_entries <- list(
    F0 = list(
      family_id = "F0",
      sire_id = "S0",
      dam_id = NA_character_,
      sire_geno = genotype["S0", ],
      dam_geno = NULL
    ),
    F1 = list(
      family_id = "F1",
      sire_id = "S0",
      dam_id = "D1",
      sire_geno = genotype["S0", ],
      dam_geno = genotype["D1", ]
    )
  )
  check_mock <- list(ref_sibs = data.frame(
    individual_id = c("A_F1_1", "A_F2_1"),
    recorded_family = c("F1", "F1"),
    status = "CONFIRMED",
    stringsAsFactors = FALSE
  ))
  cluster_ids <- rownames(cluster)

  consistent <- indirect(
    family_id = "F0",
    cluster_ids = cluster_ids,
    parent_entries = parent_entries,
    reference_check = list(ref_sibs = check_mock$ref_sibs[1, , drop = FALSE]),
    genotype = genotype,
    population_af = af,
    error_rate = rep(0.02, n_markers),
    ref_sib_contamination = 0.02,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    tau_relation_bf = log(10),
    min_effective_markers = 20L
  )
  expect_identical(consistent$status, "CONSISTENT")
  expect_identical(consistent$offspring_families, "F1")

  contradicted <- indirect(
    family_id = "F0",
    cluster_ids = cluster_ids,
    parent_entries = parent_entries,
    reference_check = list(ref_sibs = check_mock$ref_sibs[2, , drop = FALSE]),
    genotype = genotype,
    population_af = af,
    error_rate = rep(0.02, n_markers),
    ref_sib_contamination = 0.02,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    tau_relation_bf = log(10),
    min_effective_markers = 20L
  )
  expect_identical(contradicted$status, "CONTRADICTED")
  expect_true(grepl("sire=S0", contradicted$detail, fixed = TRUE))

  no_parents <- indirect(
    family_id = "F0",
    cluster_ids = cluster_ids,
    parent_entries = list(F0 = list(
      family_id = "F0",
      sire_id = NA_character_,
      dam_id = NA_character_,
      sire_geno = NULL,
      dam_geno = NULL
    )),
    reference_check = check_mock,
    genotype = genotype,
    population_af = af,
    error_rate = rep(0.02, n_markers),
    ref_sib_contamination = 0.02,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    tau_relation_bf = log(10),
    min_effective_markers = 20L
  )
  expect_identical(no_parents$status, "NOT_AVAILABLE")

  no_offspring <- indirect(
    family_id = "F0",
    cluster_ids = cluster_ids,
    parent_entries = parent_entries["F0"],
    reference_check = check_mock,
    genotype = genotype,
    population_af = af,
    error_rate = rep(0.02, n_markers),
    ref_sib_contamination = 0.02,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    tau_relation_bf = log(10),
    min_effective_markers = 20L
  )
  expect_identical(no_offspring$status, "NOT_AVAILABLE")
})

test_that("cluster evidence prunes a contaminating member and rejects a weak cluster", {
  evidence_fn <- getFromNamespace(".cso_cluster_evidence", test_pkg_name())
  set.seed(37)
  n_markers <- 300L
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("S0", "D0", "S2", "D2")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  genotype <- rbind(
    .cso_child(founders["S0", ], founders["D0", ], 1L, "A_F0_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 6L, "T_F0_", marker_ids),
    .cso_child(founders["S2", ], founders["D2", ], 1L, "T_X_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  error_rate <- rep(0.02, n_markers)

  pruned <- evidence_fn(
    genotype = genotype,
    ref_sib_id = "A_F0_1",
    candidate_ids = c(paste0("T_F0_", 1:6), "T_X_1"),
    population_af = af,
    error_rate = error_rate,
    ref_sib_contamination = 0.02,
    min_effective_markers = 20L
  )
  expect_true(pruned$pass)
  expect_identical(pruned$members, paste0("T_F0_", 1:6))
  expect_gte(pruned$cluster_gap_log_bf, log(100))
  expect_gte(pruned$min_member_cavity_log_bf, log(100))
  expect_gte(pruned$min_member_cavity_fs_vs_hs_log_bf, log(100))

  weak <- evidence_fn(
    genotype = genotype,
    ref_sib_id = "A_F0_1",
    candidate_ids = c(paste0("T_F0_", 1:3), "T_X_1"),
    population_af = af,
    error_rate = error_rate,
    ref_sib_contamination = 0.02,
    min_effective_markers = 20L,
    min_tests = 5L
  )
  expect_false(weak$pass)

  kept <- evidence_fn(
    genotype = genotype,
    ref_sib_id = "A_F0_1",
    candidate_ids = c(paste0("T_F0_", 1:3), "T_X_1"),
    population_af = af,
    error_rate = error_rate,
    ref_sib_contamination = 0.02,
    min_effective_markers = 20L,
    min_tests = 3L
  )
  expect_true(kept$pass)
  expect_identical(kept$members, paste0("T_F0_", 1:3))
})

test_that("cluster_self_only = FALSE restores the pre-tier pipeline exactly", {
  sim <- .cso_sim()
  ref_check <- .cso_check(sim)
  result_on <- .cso_assign(sim, ref_check)
  result_off <- .cso_assign(sim, ref_check, cluster_self_only = FALSE)

  expect_false("label_evidence_scope" %in% names(result_off$assignment))
  expect_false("no_indirect_parentage_evidence" %in% names(result_off$assignment))
  expect_null(result_off$cluster_self_only)
  expect_null(result_off$params$cluster_self_only)

  on <- result_on$assignment
  off <- result_off$assignment
  members <- result_on$cluster_self_only$members$individual_id
  shared_cols <- setdiff(
    intersect(names(on), names(off)),
    c("label_evidence_scope", "no_indirect_parentage_evidence")
  )
  off_aligned <- off[match(on$individual_id, off$individual_id), shared_cols]
  on_shared <- on[, shared_cols]
  non_member <- !on$individual_id %in% members
  expect_identical(
    on_shared[non_member, , drop = FALSE],
    off_aligned[non_member, , drop = FALSE]
  )
  changed <- vapply(shared_cols, function(col) {
    !identical(on_shared[[col]][!non_member], off_aligned[[col]][!non_member])
  }, logical(1))
  expect_identical(
    sort(names(changed)[changed]),
    c(
      "assigned_family", "conflict_expected", "conflict_flag",
      "conflict_tail_p", "reject_reason", "review_reason", "status"
    )
  )
  review_columns <- c(
    "conflict_expected", "conflict_tail_p", "conflict_flag", "review_reason"
  )
  expect_true(all(is.na(on[on$individual_id %in% members, review_columns])))

  stripped <- result_on
  stripped$assignment <- stripped$assignment[, shared_cols]
  stripped$cluster_self_only <- NULL
  stripped$params$cluster_self_only <- NULL
  baseline <- result_off
  baseline$assignment <- baseline$assignment[, shared_cols]
  member_free <- !result_on$assignment$individual_id %in% members
  expect_identical(
    stripped$assignment[member_free, , drop = FALSE],
    baseline$assignment[
      match(stripped$assignment$individual_id[member_free], baseline$assignment$individual_id),
      ,
      drop = FALSE
    ]
  )
  # The post-assignment error-consistency diagnostic (design 4.2.2) is a
  # declared additive component derived from the final `assignment`, so it
  # changes exactly where the tier's decisions change. The claim under test is
  # that every other component is untouched by the flag.
  for (component in setdiff(
    names(stripped),
    c("assignment", "error_consistency")
  )) {
    expect_identical(stripped[[component]], baseline[[component]])
  }
})

test_that("with no tier target the enabled flag adds only the declared additions", {
  sim <- .cso_sim(n_f0_tests = 6L, n_extra_tests = 0L)
  sim$ref_sibs <- sim$ref_sibs[sim$ref_sibs$family_id != "F0", , drop = FALSE]
  sim$parents <- sim$parents[sim$parents$family_id != "F0", , drop = FALSE]
  sim$test_ids <- paste0("T_F1_", 1:3)
  ref_check <- .cso_check(sim)
  result_on <- .cso_assign(sim, ref_check)
  result_off <- .cso_assign(sim, ref_check, cluster_self_only = FALSE)

  expect_identical(result_on$cluster_self_only$n_target_families, 0L)
  expect_identical(result_on$cluster_self_only$n_assigned, 0L)
  shared_cols <- setdiff(
    intersect(names(result_on$assignment), names(result_off$assignment)),
    c("label_evidence_scope", "no_indirect_parentage_evidence")
  )
  stripped <- result_on
  stripped$assignment <- stripped$assignment[, shared_cols]
  stripped$cluster_self_only <- NULL
  stripped$params$cluster_self_only <- NULL
  baseline <- result_off
  baseline$assignment <- baseline$assignment[, shared_cols]
  expect_identical(stripped, baseline)
})

test_that("the tier acts on the public Static decision", {
  sim <- .cso_sim(seed = 41, n_markers = 150L, n_extra_tests = 0L)
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  asgn <- result$assignment

  tier_rows <- asgn[asgn$individual_id %in% paste0("T_F0_", 1:6), ]
  expect_true(all(tier_rows$status == "ASSIGNED"))
  expect_true(all(tier_rows$assigned_family == "F0"))
  expect_true(all(tier_rows$label_evidence_scope == "CLUSTER_SELF_ONLY"))
})

# The cluster kernels accumulate an additive joint log state over children, so
# each leave-one-out score is obtained by subtracting that child's contribution.
# These tests pin the shortcut to an explicit recomputation of every peer set.
.cso_cavity_reference <- function(genotype, member_ids, scores, population_af,
                                  error_rate, ref_sib_contamination) {
  fs_vs_u <- stats::setNames(rep(NA_real_, length(member_ids)), member_ids)
  fs_vs_hs <- fs_vs_u
  for (individual_id in member_ids) {
    peers <- setdiff(member_ids, individual_id)
    peer_scores <- .cso_cluster_scores(
      genotype, peers, population_af, error_rate, ref_sib_contamination
    )
    background <- .background_loglik(
      genotype[individual_id, ], population_af, error_rate
    )
    fs_contrib <- scores$full_sib_loglik - peer_scores$full_sib_loglik
    hs_contrib <- scores$half_sib_loglik - peer_scores$half_sib_loglik
    fs_vs_u[[individual_id]] <- fs_contrib - background
    fs_vs_hs[[individual_id]] <- fs_contrib - hs_contrib
  }
  list(fs_vs_u = fs_vs_u, fs_vs_hs = fs_vs_hs)
}

.cso_cavity_case <- function(seed, n_markers, n_children, missing_rate,
                             error_value, contamination) {
  set.seed(seed)
  allele_frequency <- stats::runif(n_markers, 0.05, 0.95)
  sire <- stats::rbinom(n_markers, 2L, allele_frequency)
  dam <- stats::rbinom(n_markers, 2L, allele_frequency)
  genotype <- t(replicate(
    n_children,
    stats::rbinom(n_markers, 1L, sire / 2) + stats::rbinom(n_markers, 1L, dam / 2)
  ))
  if (missing_rate > 0) {
    genotype[sample.int(length(genotype), floor(missing_rate * length(genotype)))] <- NA
  }
  rownames(genotype) <- paste0("T", seq_len(n_children))
  colnames(genotype) <- paste0("M", seq_len(n_markers))
  list(
    genotype = genotype,
    member_ids = rownames(genotype),
    population_af = allele_frequency,
    error_rate = rep(error_value, n_markers),
    ref_sib_contamination = contamination
  )
}

test_that("leave-one-out cluster evidence matches an explicit peer recomputation", {
  cases <- list(
    list(seed = 101, n_markers = 200L, n_children = 6L, missing_rate = 0,
         error_value = 0.001, contamination = 0.01),
    list(seed = 102, n_markers = 200L, n_children = 5L, missing_rate = 0.1,
         error_value = 0.001, contamination = 0.01),
    list(seed = 103, n_markers = 150L, n_children = 4L, missing_rate = 0.05,
         error_value = 0, contamination = 0),
    list(seed = 104, n_markers = 150L, n_children = 2L, missing_rate = 0,
         error_value = 0.01, contamination = 0.05)
  )
  for (case in cases) {
    fixture <- do.call(.cso_cavity_case, case)
    scores <- .cso_cluster_scores(
      fixture$genotype, fixture$member_ids, fixture$population_af,
      fixture$error_rate, fixture$ref_sib_contamination, cavity = TRUE
    )
    shortcut <- .cso_member_cavity(
      fixture$genotype, fixture$member_ids, scores, fixture$population_af,
      fixture$error_rate, fixture$ref_sib_contamination
    )
    reference <- .cso_cavity_reference(
      fixture$genotype, fixture$member_ids, scores, fixture$population_af,
      fixture$error_rate, fixture$ref_sib_contamination
    )
    expect_equal(shortcut$fs_vs_u, reference$fs_vs_u, tolerance = 1e-8)
    expect_equal(shortcut$fs_vs_hs, reference$fs_vs_hs, tolerance = 1e-8)
    expect_named(shortcut$fs_vs_u, fixture$member_ids)
    expect_named(shortcut$fs_vs_hs, fixture$member_ids)
  }
})

test_that("cavity mode leaves the aggregate cluster logliks unchanged", {
  fixture <- .cso_cavity_case(105, 180L, 5L, 0.08, 0.001, 0.01)
  plain <- .cso_cluster_scores(
    fixture$genotype, fixture$member_ids, fixture$population_af,
    fixture$error_rate, fixture$ref_sib_contamination
  )
  with_cavity <- .cso_cluster_scores(
    fixture$genotype, fixture$member_ids, fixture$population_af,
    fixture$error_rate, fixture$ref_sib_contamination, cavity = TRUE
  )
  expect_identical(plain$full_sib_loglik, with_cavity$full_sib_loglik)
  expect_identical(plain$half_sib_loglik, with_cavity$half_sib_loglik)
  expect_identical(plain$effective_marker_count, with_cavity$effective_marker_count)
  expect_identical(plain$cluster_gap_log_bf, with_cavity$cluster_gap_log_bf)
  expect_null(plain$full_sib_cavity_loglik)
  expect_length(with_cavity$full_sib_cavity_loglik, length(fixture$member_ids))
})

# Two-target scenario: F0 and FB are both frozen `0P+1O` families with an
# unsampled recorded parent pair. When `shared = TRUE` both reference siblings and all
# twelve tests descend from the same pair S0 x D0, so the two targets form the
# same cluster out of the shared REJECT pool; when FALSE each target has its
# own pair and the clusters are disjoint.
.cso_two_target_sim <- function(seed = 41, n_markers = 300L, shared = TRUE) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("S0", "D0", "S1", "D1", "S3", "D3")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  b_sire <- if (shared) "S0" else "S3"
  b_dam <- if (shared) "D0" else "D3"
  genotype <- rbind(
    founders[c("S1", "D1"), ],
    .cso_child(founders["S1", ], founders["D1", ], 3L, "A_F1_", marker_ids),
    .cso_child(founders["S1", ], founders["D1", ], 3L, "T_F1_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 1L, "A_F0_", marker_ids),
    .cso_child(founders["S0", ], founders["D0", ], 6L, "T_F0_", marker_ids),
    .cso_child(founders[b_sire, ], founders[b_dam, ], 1L, "A_FB_", marker_ids),
    .cso_child(founders[b_sire, ], founders[b_dam, ], 6L, "T_FB_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F0", "FB", "F1"),
      sire_id = c(NA_character_, NA_character_, "S1"),
      dam_id = c(NA_character_, NA_character_, "D1"),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c(paste0("A_F1_", 1:3), "A_F0_1", "A_FB_1"),
      family_id = c(rep("F1", 3L), "F0", "FB"),
      weight = 1,
      stringsAsFactors = FALSE
    ),
    test_ids = c(paste0("T_F1_", 1:3), paste0("T_F0_", 1:6), paste0("T_FB_", 1:6)),
    population_af = af
  )
}

# Reverse the row order of the reference tables without changing their content.
.cso_reverse_tables <- function(sim) {
  sim$parents <- sim$parents[rev(seq_len(nrow(sim$parents))), , drop = FALSE]
  sim$ref_sibs <- sim$ref_sibs[rev(seq_len(nrow(sim$ref_sibs))), , drop = FALSE]
  rownames(sim$parents) <- NULL
  rownames(sim$ref_sibs) <- NULL
  sim
}

test_that("targets competing for the same tests all withhold assignment", {
  sim <- .cso_two_target_sim(shared = TRUE)
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)

  families <- result$cluster_self_only$families
  expect_identical(sort(families$family_id), c("F0", "FB"))
  expect_true(all(families$outcome == "COMPETING_CLUSTER_TARGET"))
  expect_identical(families$competing_families[families$family_id == "F0"], "FB")
  expect_identical(families$competing_families[families$family_id == "FB"], "F0")
  # The rival is detected before the registered-competitor and indirect
  # parentage screens run, so those stay unevaluated.
  expect_true(all(families$indirect_parentage == "NOT_EVALUATED"))
  expect_identical(result$cluster_self_only$n_assigned, 0L)

  contested <- result$assignment[
    result$assignment$individual_id %in% c(paste0("T_F0_", 1:6), paste0("T_FB_", 1:6)),
  ]
  expect_true(all(contested$status == "REJECT"))
  expect_true(all(is.na(contested$label_evidence_scope)))
})

test_that("disjoint targets are both assigned and the tier ignores table order", {
  sim <- .cso_two_target_sim(shared = FALSE)
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)

  families <- result$cluster_self_only$families
  expect_identical(sort(families$family_id), c("F0", "FB"))
  expect_true(all(families$outcome == "ASSIGNED"))
  expect_true(all(is.na(families$competing_families)))
  expect_identical(sort(families$n_cluster_tests), c(6L, 6L))
  # Every target screens the whole REJECT pool, not the leftovers of the
  # targets processed before it.
  expect_identical(length(unique(families$n_reject_pool)), 1L)

  members <- result$cluster_self_only$members
  expect_identical(
    sort(members$individual_id[members$family_id == "F0"]),
    paste0("T_F0_", 1:6)
  )
  expect_identical(
    sort(members$individual_id[members$family_id == "FB"]),
    paste0("T_FB_", 1:6)
  )

  reversed <- .cso_assign(.cso_reverse_tables(sim), .cso_check(.cso_reverse_tables(sim)))
  key <- function(res) {
    asgn <- res$assignment[order(res$assignment$individual_id), ]
    asgn[, c("individual_id", "status", "assigned_family", "label_evidence_scope")]
  }
  expect_equal(key(reversed), key(result), ignore_attr = TRUE)
})

# ============================================================================
# CXR-3 (Codex independent acceptance 2026-09-17, P1): cluster assignment under
# an empty formal reference was overwritten by the tail
#
# Scenario: only one 0P+1O family is left in the library (`parents = NULL`,
# keeping only the F0 reference sibling), and after the reference check zero families are formally
# scoreable. Static CSO post-processing has already confirmed 6 offspring
# (`cluster_self_only$n_assigned = 6`, family `outcome = "ASSIGNED"`), but the
# public `assignment` was all rewritten to REJECT by the empty-reference
# normalization at the end -- self-contradictory within the same object; the
# Joint route also lacked two columns and two components because it skipped the
# shared post-processing. The S3 post-processing chain and S4 normalization must
# preserve the confirmed cluster decision.
# ============================================================================

.cso_empty_reference_sim <- function() {
  sim <- .cso_sim(seed = 41, n_markers = 150L, n_extra_tests = 0L)
  sim$parents <- NULL
  sim$ref_sibs <- sim$ref_sibs[sim$ref_sibs$family_id == "F0", , drop = FALSE]
  sim$test_ids <- sim$test_ids[grepl("T_F0", sim$test_ids)]
  sim
}

test_that("CXR-3: an empty formal reference keeps the CLUSTER_SELF_ONLY decision", {
  sim <- .cso_empty_reference_sim()
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  asgn <- result$assignment

  # Facts at the reference check level are unchanged: no family passes the formal scoring
  # threshold.
  expect_true(isTRUE(result$params$no_eligible_reference))
  expect_identical(result$params$eligible_family_count, 0L)
  expect_identical(ncol(result$score_matrix), 0L)

  # But the cluster evidence itself is usable assignment evidence: the 6
  # offspring keep their assignment under the existing criterion and are not
  # rewritten by normalization.
  tier_rows <- asgn[asgn$individual_id %in% paste0("T_F0_", 1:6), ]
  expect_identical(nrow(tier_rows), 6L)
  expect_true(all(tier_rows$status == "ASSIGNED"))
  expect_true(all(tier_rows$assigned_family == "F0"))
  expect_identical(unique(tier_rows$reject_reason), "")
  expect_true(all(tier_rows$label_evidence_scope == "CLUSTER_SELF_ONLY"))
  expect_true(all(tier_rows$no_indirect_parentage_evidence))

  # The public table must agree with the diagnostic counters from the same run
  # (this is exactly the registered counterexample).
  expect_identical(result$cluster_self_only$n_assigned, 6L)
  expect_identical(result$cluster_self_only$families$outcome, "ASSIGNED")
  expect_identical(
    sort(result$cluster_self_only$members$individual_id),
    paste0("T_F0_", 1:6)
  )
  expect_identical(sum(asgn$status == "ASSIGNED"), result$cluster_self_only$n_assigned)
  # Design §2.4: the remaining set is decided by `status`, and offspring that
  # obtained an assignment no longer enter the rebuild set.
  expect_identical(sum(asgn$status == "REJECT"), 0L)
  expect_false(any(grepl(
    "no_eligible_reference;", asgn$reject_reason, fixed = TRUE
  )))
})

test_that("CXR-3: the diagnostic keeps a zero-call row for an unregistered assigned family", {
  sim <- .cso_empty_reference_sim()
  ref_check <- .cso_check(sim)
  result <- .cso_assign(sim, ref_check)
  diagnostic <- result$error_consistency

  # The final reference table is empty, yet the business assignment hands six
  # tests to F0 (CLUSTER_SELF_ONLY). The published contract is one `by_family`
  # row per family carrying assigned individuals; a family outside the
  # reference table is reported as a `no_trio` zero-call row instead of
  # vanishing from the table.
  expect_identical(nrow(result$reference_family_table), 0L)
  expect_identical(diagnostic$by_family$family_id, "F0")
  expect_identical(diagnostic$by_family$n_included, 0L)
  expect_identical(diagnostic$by_family$n_calls, 0)
  expect_identical(diagnostic$by_family$status, "INSUFFICIENT")
  expect_identical(diagnostic$by_family$note, "no_trio")

  # The six individuals are classified once, under `n_not_registered_family`;
  # the new family row must not leak them into a zero-call class.
  expect_identical(diagnostic$settings$excluded$n_not_registered_family, 6L)
  expect_identical(diagnostic$settings$excluded$n_no_trio_family, 0L)
  expect_identical(
    sum(unlist(diagnostic$settings$excluded, use.names = FALSE)) +
      diagnostic$overall$n_included,
    nrow(result$assignment)
  )
  expect_identical(diagnostic$overall$note, "no_scoring_reference")
})

# Round-3 regression (publication check vs. CLUSTER_SELF_ONLY). The screened
# publish check runs after the tier promotes its members, so it can refuse an
# individual that was already bound. The refusal must clear every piece of
# successful-assignment evidence: the row fields and the published tier
# diagnostics alike. An exact scan must leave a genuine binding untouched.
#
# The catalog adds two spare sires and two spare dams so the screened top-2
# retention cannot cover the F0 cluster's true parent pair while the legal
# universe stays non-empty.
.cso_scope_fixture <- function() {
  sim <- .cso_sim()
  set.seed(31415)
  sim$genotype <- rbind(
    sim$genotype,
    S_EXTRA = stats::rbinom(ncol(sim$genotype), 2L, sim$population_af),
    D_EXTRA = stats::rbinom(ncol(sim$genotype), 2L, sim$population_af),
    S_EXTRA2 = stats::rbinom(ncol(sim$genotype), 2L, sim$population_af),
    D_EXTRA2 = stats::rbinom(ncol(sim$genotype), 2L, sim$population_af)
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c("S1", "S_EXTRA", "S_EXTRA2", "D1", "D_EXTRA", "D_EXTRA2"),
      role = rep(c("SIRE", "DAM"), each = 3L)
    ),
    genotype = sim$genotype
  )
  list(sim = sim, catalog = catalog)
}

.cso_scope_params <- function(fixture) {
  c(fixture$sim, list(
    candidate_parents = fixture$catalog,
    error_rate = 0.02,
    backend = "R",
    control = list(
      ref_sib_contamination = 0.02,
      min_effective_markers = 20L,
      single_parent_cluster_check = FALSE,
      cluster_self_only = TRUE
    )
  ))
}

.cso_scope_options <- function(top) {
  list(
    sibswift.x_scope = "screened", sibswift.x_screen_top = top,
    sibswift.x_screen_slack = 0, sibswift.x_expand = 0L,
    sibswift.x_expand_rounds = 0L, sibswift.x_expand_pairs = 0
  )
}

test_that("a screened refusal after CSO promotion clears the binding evidence", {
  fixture <- .cso_scope_fixture()
  promoted_before <- NULL
  original <- getFromNamespace(".cso_tier_or_null", test_pkg_name())
  result <- testthat::with_mocked_bindings(
    withr::with_options(
      .cso_scope_options(2L),
      suppressMessages(do.call(assign_families, .cso_scope_params(fixture)))
    ),
    .cso_tier_or_null = function(...) {
      out <- original(...)
      promoted_before <<- out
      out
    },
    .package = test_pkg_name()
  )
  # The tier really did promote the cluster before the publish check saw it;
  # otherwise this test would prove nothing about the cleanup.
  expect_equal(
    sum(promoted_before$assignment$label_evidence_scope %in%
      "CLUSTER_SELF_ONLY", na.rm = TRUE),
    6L
  )

  assignment <- result$assignment
  six <- assignment$individual_id[grepl("^T_F0_", assignment$individual_id)]
  expect_length(six, 6L)
  rows <- assignment[match(six, assignment$individual_id), , drop = FALSE]
  expect_true(all(rows$status %in% "REJECT"))
  expect_true(all(rows$assigned_family %in% "REJECT"))
  expect_true(all(rows$x_search_incomplete %in% TRUE))
  expect_true(all(is.na(rows$label_evidence_scope)))
  expect_true(all(is.na(rows$no_indirect_parentage_evidence)))

  diagnostics <- result$cluster_self_only
  expect_equal(diagnostics$n_assigned, 0L)
  expect_identical(nrow(diagnostics$members), 0L)
  family <- diagnostics$families[
    diagnostics$families$family_id %in% "F0", , drop = FALSE
  ]
  expect_identical(family$outcome, "REFUSED_BY_X_SCOPE")
  expect_setequal(diagnostics$refused_members$individual_id, six)
  expect_true(all(diagnostics$refused_members$family_id %in% "F0"))
})

test_that("an exact screened scan leaves a genuine CSO binding intact", {
  fixture <- .cso_scope_fixture()
  result <- withr::with_options(
    .cso_scope_options(10L),
    suppressMessages(do.call(assign_families, .cso_scope_params(fixture)))
  )
  assignment <- result$assignment
  six <- assignment$individual_id[grepl("^T_F0_", assignment$individual_id)]
  rows <- assignment[match(six, assignment$individual_id), , drop = FALSE]
  expect_true(all(rows$status %in% "ASSIGNED"))
  expect_true(all(rows$assigned_family %in% "F0"))
  expect_true(all(rows$label_evidence_scope %in% "CLUSTER_SELF_ONLY"))
  expect_true(all(rows$no_indirect_parentage_evidence %in% TRUE))

  diagnostics <- result$cluster_self_only
  expect_equal(diagnostics$n_assigned, 6L)
  expect_identical(nrow(diagnostics$members), 6L)
  family <- diagnostics$families[
    diagnostics$families$family_id %in% "F0", , drop = FALSE
  ]
  expect_identical(family$outcome, "ASSIGNED")
  expect_null(diagnostics$refused_members)
})
