# test-shared-parent-resolution.R — Shared-parent resolution check (design §4.6)
#
# Topology exemption is not absorption authorization: when a reuse flag is on
# and the top-1 node is single-parent, the assignment must be distinguishable
# from every registered/X combination sharing the known parent, otherwise the
# test is rejected with `shared_parent_unresolved;`.

.resolution_child <- function(sire, dam, n, prefix, marker_ids) {
  out <- t(vapply(seq_len(n), function(i) {
    stats::rbinom(length(marker_ids), 1L, sire / 2) +
      stats::rbinom(length(marker_ids), 1L, dam / 2)
  }, numeric(length(marker_ids))))
  rownames(out) <- paste0(prefix, seq_len(n))
  colnames(out) <- marker_ids
  out
}

# sim-1a structure: F1/F2 are single-parent families sharing dam D1; POLL_TST
# are offspring of D1 and an unsampled sire U3 (unknown-source half-sibs).
.resolution_shared_dam_sim <- function(seed = 42, n_markers = 200L) {
  set.seed(seed)
  marker_ids <- paste0("SNP", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.1, 0.9)
  names(af) <- marker_ids
  founders <- matrix(
    stats::rbinom(4 * n_markers, 2L, af),
    nrow = 4,
    dimnames = list(c("D1", "U1", "U2", "U3"), marker_ids)
  )
  genotype <- rbind(
    founders["D1", , drop = FALSE],
    .resolution_child(founders["U1", ], founders["D1", ], 3L, "F1_ANC", marker_ids),
    .resolution_child(founders["U2", ], founders["D1", ], 3L, "F2_ANC", marker_ids),
    .resolution_child(founders["U3", ], founders["D1", ], 5L, "POLL_TST", marker_ids),
    .resolution_child(founders["U2", ], founders["D1", ], 5L, "F2_TST", marker_ids)
  )
  storage.mode(genotype) <- "integer"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F1", "F2"),
      sire_id = c(NA_character_, NA_character_),
      dam_id = c("D1", "D1"),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c(paste0("F1_ANC", 1:3), paste0("F2_ANC", 1:3)),
      family_id = c(rep("F1", 3), rep("F2", 3)),
      stringsAsFactors = FALSE
    ),
    test_ids = c(paste0("POLL_TST", 1:5), paste0("F2_TST", 1:5)),
    population_af = af,
    founders = founders
  )
}

.resolution_assign <- function(scenario, ..., mating_system = list(
                                 allow_sire_reuse = TRUE,
                                 allow_dam_reuse = TRUE
                               ), control = list()) {
  suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    reference_policy = "none",
    mating_system = mating_system,
    population_af = scenario$population_af,
    error_rate = 0.005,
    backend = "R",
    control = control,
    ...
  ))
}

test_that("absorbed unknown-source half-sibs flip from misassignment to shared_parent_unresolved", {
  scenario <- .resolution_shared_dam_sim()
  pollution <- paste0("POLL_TST", 1:5)

  no_check <- .resolution_assign(scenario, control = list(tau_resolution_bf = -Inf))
  no_check_rows <- no_check$assignment[
    match(pollution, no_check$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(no_check_rows$status == "ASSIGNED"))
  expect_true(all(no_check_rows$assigned_family %in% c("F1", "F2")))

  checked <- .resolution_assign(scenario)
  rows <- checked$assignment[
    match(pollution, checked$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(rows$status == "REJECT"))
  expect_true(all(rows$assigned_family == "REJECT"))
  expect_true(all(grepl(
    "shared_parent_unresolved;",
    rows$reject_reason,
    fixed = TRUE
  )))
  expect_true(all(grepl("D1", rows$shared_parent_annotation, fixed = TRUE)))
  expect_true(all(grepl(
    "shared_parent_unresolved:",
    rows$shared_parent_annotation,
    fixed = TRUE
  )))
  expect_true(all(rows$assigned_node_type == "registered_cross"))
  expect_true(all(rows$relation_gate_scope == "SINGLE_PARENT_DEGENERATE_EXEMPT"))
  expect_true(all(rows$resolution_gap_log_bf < checked$params$tau_resolution_bf))
  expect_identical(checked$params$tau_resolution_bf, log(10))
})

test_that("true full-sibs of a single-parent family keep a large resolution gap", {
  scenario <- .resolution_shared_dam_sim()
  checked <- .resolution_assign(scenario)
  rows <- checked$assignment[
    match(paste0("F2_TST", 1:5), checked$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(rows$status == "ASSIGNED"))
  expect_true(all(rows$assigned_family == "F2"))
  expect_true(all(rows$resolution_gap_log_bf >= log(10)))
  expect_true(all(is.finite(rows$resolution_gap_log_bf)))
})

test_that("explicit tau_resolution_bf overrides tau_relation_bf", {
  scenario <- .resolution_shared_dam_sim()
  checked <- .resolution_assign(scenario, control = list(tau_resolution_bf = 1e6))
  rows <- checked$assignment[
    match(paste0("F2_TST", 1:5), checked$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_identical(checked$params$tau_resolution_bf, 1e6)
  expect_true(all(rows$status == "REJECT"))
  expect_true(all(grepl(
    "shared_parent_unresolved;",
    rows$reject_reason,
    fixed = TRUE
  )))
})

test_that("reuse-off behaviour is bitwise identical with and without the check", {
  scenario <- .resolution_shared_dam_sim()
  default_run <- .resolution_assign(scenario, mating_system = NULL)
  disabled_run <- .resolution_assign(
    scenario,
    mating_system = NULL,
    control = list(tau_resolution_bf = -Inf)
  )
  expect_identical(default_run$assignment, disabled_run$assignment)
  expect_identical(default_run$topk, disabled_run$topk)
  expect_true(all(is.na(default_run$assignment$resolution_gap_log_bf)))
  expect_true(all(default_run$assignment$status[
    default_run$assignment$individual_id %in% paste0("F2_TST", 1:5)
  ] == "ASSIGNED"))
})

test_that("two-parent top-1 nodes are exempt from the resolution check", {
  scenario <- .resolution_shared_dam_sim()
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("U1", "U2"),
    dam_id = c("D1", "D1"),
    stringsAsFactors = FALSE
  )
  genotype <- rbind(
    scenario$genotype,
    scenario$founders[c("U1", "U2"), , drop = FALSE]
  )
  storage.mode(genotype) <- "integer"
  two_parent <- scenario
  two_parent$genotype <- genotype
  two_parent$parents <- parents
  run_default <- .resolution_assign(two_parent)
  run_disabled <- .resolution_assign(two_parent, control = list(tau_resolution_bf = -Inf))
  expect_identical(run_default$assignment, run_disabled$assignment)
  expect_identical(run_default$topk, run_disabled$topk)
  expect_true(all(is.na(run_default$assignment$resolution_gap_log_bf)))
  expect_true(all(run_default$assignment$relation_gate_scope == "STANDARD"))
  expect_true(all(run_default$assignment$status[
    run_default$assignment$individual_id %in% paste0("F2_TST", 1:5)
  ] == "ASSIGNED"))
})

test_that("an empty sharing set still compares against the family's own half-sib", {
  # An empty sharing set must not let the resolution check spin idle: when no
  # **other recorded family** shares the parent, the comparator drops to the
  # family's own half-sib column. Here F1 records dam = D1, and POLL_TST's true
  # dam is also D1 with a different sire -- this is exactly the absorption path
  # that would occur if the topology exemption had no compensating check.
  scenario <- .resolution_shared_dam_sim()
  genotype <- rbind(
    scenario$genotype,
    D2 = stats::rbinom(
      ncol(scenario$genotype),
      2L,
      scenario$population_af
    )
  )
  storage.mode(genotype) <- "integer"
  lonely <- scenario
  lonely$genotype <- genotype
  lonely$parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c(NA_character_, NA_character_),
    dam_id = c("D1", "D2"),
    stringsAsFactors = FALSE
  )
  run_default <- .resolution_assign(lonely)
  run_disabled <- .resolution_assign(lonely, control = list(tau_resolution_bf = -Inf))

  pollution <- paste0("POLL_TST", 1:5)
  poll <- run_default$assignment[
    match(pollution, run_default$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(poll$status == "REJECT"))
  expect_true(all(grepl(
    "shared_parent_unresolved;",
    poll$reject_reason,
    fixed = TRUE
  )))
  expect_true(all(poll$resolution_gap_log_bf < run_default$params$tau_resolution_bf))

  # True FS offspring are unaffected: their own half-sib column is far below the
  # FS likelihood.
  true_fs <- run_default$assignment[
    match(paste0("F2_TST", 1:5), run_default$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(true_fs$status == "ASSIGNED"))
  expect_true(all(true_fs$assigned_family == "F2"))
  expect_true(all(true_fs$resolution_gap_log_bf >= log(10)))

  # With the check disabled, the contaminated individual is absorbed into F1:
  # spinning idle is exactly what causes this absorption path.
  off <- run_disabled$assignment[
    match(pollution, run_disabled$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(any(off$assigned_family %in% "F1"))
})

# 7016-type: the competing X combination has a genotyped sire that does not
# match the test, so the combination is distinguishable and assignment stands;
# unknown-source half-sibs cannot be resolved against the X node and reject.
.resolution_x_scenario <- function(seed = 7016, n_markers = 300L) {
  set.seed(seed)
  marker_ids <- paste0("SNP", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.1, 0.9)
  names(af) <- marker_ids
  founders <- matrix(
    stats::rbinom(5 * n_markers, 2L, af),
    nrow = 5,
    dimnames = list(c("D1", "U1", "U2", "SX", "DY"), marker_ids)
  )
  genotype <- rbind(
    founders[c("D1", "SX", "DY"), ],
    .resolution_child(founders["U1", ], founders["D1", ], 3L, "F1_ANC", marker_ids),
    .resolution_child(founders["U1", ], founders["D1", ], 5L, "F1_TST", marker_ids),
    .resolution_child(founders["U2", ], founders["D1", ], 5L, "POLL_TST", marker_ids)
  )
  storage.mode(genotype) <- "integer"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = "F1",
      sire_id = NA_character_,
      dam_id = "D1",
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = paste0("F1_ANC", 1:3),
      family_id = "F1",
      stringsAsFactors = FALSE
    ),
    candidates = .build_candidate_parents(
      role_table = data.frame(
        sample_id = c("SX", "DY"),
        role = c("SIRE", "DAM"),
        stringsAsFactors = FALSE
      ),
      genotype = genotype
    ),
    test_ids = c(paste0("F1_TST", 1:5), paste0("POLL_TST", 1:5)),
    population_af = af
  )
}

test_that("X competitor with a genotyped non-matching sire keeps true offspring assigned", {
  scenario <- .resolution_x_scenario()
  result <- suppressMessages(assign_families(genotype = scenario$genotype, parents = scenario$parents,
                             ref_sibs = scenario$ref_sibs, test_ids = scenario$test_ids, candidate_parents = scenario$
                               candidates, reference_policy = "strict", mating_system = list(
                               allow_sire_reuse = TRUE, allow_dam_reuse = TRUE), population_af = scenario$
                               population_af, error_rate = 0.005, backend = "R", control = list(
                               min_effective_markers = 20L, store_full_matrices = TRUE)))
  expect_true(any(grepl(
    "VIRTUAL:SXxD1",
    colnames(result$predictive_loglik_matrix),
    fixed = TRUE
  )))
  rows <- result$assignment[
    match(paste0("F1_TST", 1:5), result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(rows$status == "ASSIGNED"))
  expect_true(all(rows$assigned_family == "F1"))
  expect_true(all(rows$resolution_gap_log_bf >= log(10)))
  expect_true(all(!grepl(
    "shared_parent_unresolved",
    rows$reject_reason,
    fixed = TRUE
  )))
})

test_that("X nodes join the resolution set and are labelled candidate", {
  scenario <- .resolution_x_scenario()
  result <- suppressMessages(assign_families(genotype = scenario$genotype, parents = scenario$parents,
                             ref_sibs = scenario$ref_sibs, test_ids = scenario$test_ids, candidate_parents = scenario$
                               candidates, reference_policy = "strict", mating_system = list(
                               allow_sire_reuse = TRUE, allow_dam_reuse = TRUE), population_af = scenario$
                               population_af, error_rate = 0.005, backend = "R", control = list(
                               min_effective_markers = 20L)))
  rows <- result$assignment[
    match(paste0("POLL_TST", 1:5), result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(rows$status == "REJECT"))
  expect_true(all(grepl(
    "shared_parent_unresolved;",
    rows$reject_reason,
    fixed = TRUE
  )))
  expect_true(all(grepl(
    "VIRTUAL:SXxD1[candidate]",
    rows$shared_parent_annotation,
    fixed = TRUE
  )))
  expect_true(all(grepl("D1", rows$shared_parent_annotation, fixed = TRUE)))
  expect_true(all(rows$assigned_node_type == "registered_cross"))

  no_check <- suppressMessages(assign_families(genotype = scenario$genotype, parents = scenario$parents,
                               ref_sibs = scenario$ref_sibs, test_ids = scenario$test_ids, candidate_parents = scenario$
                                 candidates, reference_policy = "strict", mating_system = list(
                                 allow_sire_reuse = TRUE, allow_dam_reuse = TRUE), population_af = scenario$
                                 population_af, error_rate = 0.005, backend = "R", control = list(
                                 min_effective_markers = 20L, tau_resolution_bf = -Inf)))
  no_check_rows <- no_check$assignment[
    match(paste0("POLL_TST", 1:5), no_check$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(no_check_rows$status == "ASSIGNED"))
  expect_true(all(no_check_rows$assigned_family == "F1"))
})

test_that("resolution metadata comes from the topology helper", {
  family_ids <- c("F1", "F2")
  mode_table <- data.frame(
    family_id = family_ids,
    has_sire = c(FALSE, TRUE),
    has_dam = c(TRUE, FALSE),
    n_known_parents = c(1L, 1L),
    n_ref_sibs = c(2L, 2L),
    mode = c("duo_ref_sib", "duo_ref_sib"),
    stringsAsFactors = FALSE
  )
  parent_entries <- list(
    F1 = list(
      family_id = "F1",
      sire_id = NA_character_,
      dam_id = "D1",
      sire_geno = NULL,
      dam_geno = NULL
    ),
    F2 = list(
      family_id = "F2",
      sire_id = "S2",
      dam_id = NA_character_,
      sire_geno = NULL,
      dam_geno = NULL
    )
  )
  reuse_on <- .relationship_topology(
    family_ids = family_ids,
    mode_table = mode_table,
    parent_entries = parent_entries,
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  )
  expect_identical(unname(reuse_on$resolution_parent_id), c("D1", "S2"))
  expect_identical(unname(reuse_on$resolution_role), c("dam", "sire"))

  reuse_off <- .relationship_topology(
    family_ids = family_ids,
    mode_table = mode_table,
    parent_entries = parent_entries,
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = FALSE)
  )
  expect_true(all(is.na(reuse_off$resolution_parent_id)))
  expect_true(all(is.na(reuse_off$resolution_role)))

  dam_only <- .relationship_topology(
    family_ids = family_ids,
    mode_table = mode_table,
    parent_entries = parent_entries,
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = TRUE)
  )
  expect_identical(unname(dam_only$resolution_parent_id), c("D1", NA_character_))
})

test_that(".resolution_gap scores max(FS, shared-parent HS) per member", {
  family_ids <- c("F1", "G1", "G2", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(10, 6, 7, 20),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(NA, 9.5, 3, 15),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(NA, 1, 1, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    )
  )
  context <- list(
    parent_id = c(F1 = "S1", G1 = NA_character_, G2 = NA_character_, OTHER = NA_character_),
    role = c(F1 = "sire", G1 = NA_character_, G2 = NA_character_, OTHER = NA_character_),
    sire_id = c(F1 = "S1", G1 = "S1", G2 = "S1", OTHER = "S9"),
    dam_id = c(F1 = NA_character_, G1 = NA_character_, G2 = NA_character_, OTHER = NA_character_),
    level = c(F1 = "confirmed", G1 = "provisional", G2 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  expect_identical(resolved$members, c("G1", "G2"))
  expect_identical(resolved$parent_id, "S1")
  expect_identical(resolved$role, "sire")
  expect_identical(resolved$argmax_member, "G1")
  expect_identical(resolved$argmax_hypothesis, "PHS")
  expect_equal(resolved$gap, 0.5, tolerance = 1e-12)

  empty <- context
  empty$sire_id <- c(F1 = "S1", G1 = "S8", G2 = "S9", OTHER = "S9")
  # When no other recorded family shares the parent, the comparator drops to
  # F1's own half-sib column and **must not return NULL** so that the caller's
  # `next` quietly skips it (fail-open). In this fixture F1's PHS column is NA
  # => no information; gap = Inf means "cannot refute", but the channel itself
  # no longer spins idle.
  own <- .resolution_gap("F1", 1L, predictive, empty)
  expect_identical(own$members, "F1")
  expect_identical(own$argmax_member, "F1")
  expect_identical(own$argmax_hypothesis, "PHS")
  expect_identical(own$gap, Inf)
})

test_that("empty sharing set still rejects when the family's own half-sib fits better", {
  family_ids <- c("F1", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(10, 20),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(12, 15),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(NA, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    )
  )
  # F1 is the only family recording S1: the sharing set is empty.
  context <- list(
    parent_id = c(F1 = "S1", OTHER = NA_character_),
    role = c(F1 = "sire", OTHER = NA_character_),
    sire_id = c(F1 = "S1", OTHER = "S9"),
    dam_id = c(F1 = NA_character_, OTHER = NA_character_),
    level = c(F1 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  expect_identical(resolved$members, "F1")
  expect_identical(resolved$argmax_hypothesis, "PHS")
  # Own PHS (12) is above FS (10) => must be judged indistinguishable, not
  # released while spinning idle.
  expect_lt(resolved$gap, log(10))
})

test_that("an empty sharing set on the dam side scores against the family's own MHS", {
  family_ids <- c("F1", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(10, 20),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(1, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(14, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    )
  )
  # F1 is the only family recording D1 => the dam-side sharing set is empty.
  context <- list(
    parent_id = c(F1 = "D1", OTHER = NA_character_),
    role = c(F1 = "dam", OTHER = NA_character_),
    sire_id = c(F1 = NA_character_, OTHER = NA_character_),
    dam_id = c(F1 = "D1", OTHER = "D9"),
    level = c(F1 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  expect_identical(resolved$role, "dam")
  expect_identical(resolved$members, "F1")
  expect_identical(resolved$argmax_hypothesis, "MHS")
  # The role must select the right column: own MHS (14) is above FS (10) =>
  # gap = -4; if the PHS column (1) were used by mistake the result would be +9
  # and the individual would be released. Identifiability is exactly what this
  # sign distinguishes.
  expect_equal(resolved$gap, -4, tolerance = 1e-12)
})

test_that("a true full-sib keeps a large gap against its own half-sib competitor", {
  family_ids <- c("F1", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(30, 5),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(7, 5),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(NA, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    )
  )
  context <- list(
    parent_id = c(F1 = "S1", OTHER = NA_character_),
    role = c(F1 = "sire", OTHER = NA_character_),
    sire_id = c(F1 = "S1", OTHER = "S9"),
    dam_id = c(F1 = NA_character_, OTHER = NA_character_),
    level = c(F1 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  # FS (30) clearly beats own PHS (7) => true full sibs are unaffected by the
  # compensating check and assignment proceeds as usual.
  expect_equal(resolved$gap, 23, tolerance = 1e-12)
  expect_gt(resolved$gap, log(10))
})

test_that("a non-empty sharing set still counts the family's own HS as a competitor (sire)", {
  family_ids <- c("F1", "G1", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(10, 6, 20),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(14, 9, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(NA, NA, NA),
      nrow = 1,
      dimnames = list("T1", family_ids)
    )
  )
  context <- list(
    parent_id = c(F1 = "S1", G1 = NA_character_, OTHER = NA_character_),
    role = c(F1 = "sire", G1 = NA_character_, OTHER = NA_character_),
    sire_id = c(F1 = "S1", G1 = "S1", OTHER = "S9"),
    dam_id = c(F1 = NA_character_, G1 = NA_character_, OTHER = NA_character_),
    level = c(F1 = "confirmed", G1 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  # The sharing set is not empty (G1 also records S1), but own PHS (14) is
  # stronger than G1's FS (6)/PHS (9). Using only other members gives
  # gap = 10 - 9 = +1 and releases the individual; design §4.6 requires f1 to
  # always be inside ResolutionSet, so the correct answer is 10 - 14 = -4.
  expect_identical(resolved$members, "G1")
  expect_identical(resolved$argmax_member, "F1")
  expect_identical(resolved$argmax_hypothesis, "PHS")
  expect_equal(resolved$gap, -4, tolerance = 1e-12)
})

test_that("a non-empty sharing set still counts the family's own HS as a competitor (dam)", {
  family_ids <- c("F1", "G1", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(10, 6, 20),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(NA, NA, NA),
      nrow = 1,
      dimnames = list("T1", family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(14, 9, 1),
      nrow = 1,
      dimnames = list("T1", family_ids)
    )
  )
  context <- list(
    parent_id = c(F1 = "D1", G1 = NA_character_, OTHER = NA_character_),
    role = c(F1 = "dam", G1 = NA_character_, OTHER = NA_character_),
    sire_id = c(F1 = NA_character_, G1 = NA_character_, OTHER = NA_character_),
    dam_id = c(F1 = "D1", G1 = "D1", OTHER = "D9"),
    level = c(F1 = "confirmed", G1 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  # The role must select the right column: own MHS (14) wins. Using the PHS
  # column by mistake (all NA in this fixture) would give gap = Inf and release.
  expect_identical(resolved$members, "G1")
  expect_identical(resolved$argmax_member, "F1")
  expect_identical(resolved$argmax_hypothesis, "MHS")
  expect_equal(resolved$gap, -4, tolerance = 1e-12)
})

test_that("the own-HS competitor does not displace a stronger other member", {
  family_ids <- c("F1", "G1")
  shared_context <- list(
    parent_id = c(F1 = "S1", G1 = NA_character_),
    role = c(F1 = "sire", G1 = NA_character_),
    sire_id = c(F1 = "S1", G1 = "S1"),
    dam_id = c(F1 = NA_character_, G1 = NA_character_),
    level = c(F1 = "confirmed", G1 = "confirmed")
  )
  # Own PHS (3) is weaker than G1's PHS (9): the winner is still G1, and the
  # self column only takes part in the maximum.
  weak_self <- list(
    predictive_loglik_matrix = matrix(c(10, 6), nrow = 1,
                                      dimnames = list("T1", family_ids)),
    paternal_half_sib_loglik_matrix = matrix(c(3, 9), nrow = 1,
                                             dimnames = list("T1", family_ids)),
    maternal_half_sib_loglik_matrix = matrix(c(NA, NA), nrow = 1,
                                             dimnames = list("T1", family_ids))
  )
  resolved <- .resolution_gap("F1", 1L, weak_self, shared_context)
  expect_identical(resolved$argmax_member, "G1")
  expect_identical(resolved$argmax_hypothesis, "PHS")
  expect_equal(resolved$gap, 1, tolerance = 1e-12)

  # G1's FS (13) wins: the argmax label switches back to "FS".
  fs_winner <- weak_self
  fs_winner$predictive_loglik_matrix <- matrix(c(10, 13), nrow = 1,
                                               dimnames = list("T1", family_ids))
  fs_winner$paternal_half_sib_loglik_matrix <- matrix(c(3, 2), nrow = 1,
                                                      dimnames = list("T1", family_ids))
  resolved_fs <- .resolution_gap("F1", 1L, fs_winner, shared_context)
  expect_identical(resolved_fs$argmax_member, "G1")
  expect_identical(resolved_fs$argmax_hypothesis, "FS")
  expect_equal(resolved_fs$gap, -3, tolerance = 1e-12)
})

test_that("argmax is resolved per individual across multiple rows", {
  family_ids <- c("F1", "G1", "OTHER")
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(10, 6, 20, 10, 9, 20, 10, 13, 20),
      nrow = 3, byrow = TRUE,
      dimnames = list(c("T1", "T2", "T3"), family_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(14, 9, 1, 3, 12, 1, 3, 2, 1),
      nrow = 3, byrow = TRUE,
      dimnames = list(c("T1", "T2", "T3"), family_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      NA_real_, nrow = 3, ncol = 3,
      dimnames = list(c("T1", "T2", "T3"), family_ids)
    )
  )
  context <- list(
    parent_id = c(F1 = "S1", G1 = NA_character_, OTHER = NA_character_),
    role = c(F1 = "sire", G1 = NA_character_, OTHER = NA_character_),
    sire_id = c(F1 = "S1", G1 = "S1", OTHER = "S9"),
    dam_id = c(F1 = NA_character_, G1 = NA_character_, OTHER = NA_character_),
    level = c(F1 = "confirmed", G1 = "confirmed", OTHER = "confirmed")
  )
  resolved <- .resolution_gap("F1", 1:3, predictive, context)
  # The three individuals are won by own PHS, G1's PHS and G1's FS
  # respectively; rows are independent with no cross-talk.
  expect_identical(resolved$argmax_member, c("F1", "G1", "G1"))
  expect_identical(resolved$argmax_hypothesis, c("PHS", "PHS", "FS"))
  expect_equal(unname(resolved$gap), c(-4, -2, -3), tolerance = 1e-12)
  expect_length(resolved$gap, 3L)
  # With multiple rows, `full_sib` is taken from the columns of the likelihood
  # matrix and keeps row names -- this is existing dimension semantics,
  # unchanged before and after the fix, not introduced by this change.
  expect_identical(names(resolved$gap), c("T1", "T2", "T3"))
})

test_that("ties fall to the earlier competitor column, never to the own-HS column", {
  family_ids <- c("F1", "G1")
  context <- list(
    parent_id = c(F1 = "S1", G1 = NA_character_),
    role = c(F1 = "sire", G1 = NA_character_),
    sire_id = c(F1 = "S1", G1 = "S1"),
    dam_id = c(F1 = NA_character_, G1 = NA_character_),
    level = c(F1 = "confirmed", G1 = "confirmed")
  )
  # Column order FS(G1) | PHS(G1) | PHS(F1). On an HS tie the earlier one wins.
  hs_tie <- list(
    predictive_loglik_matrix = matrix(c(10, 6), nrow = 1,
                                      dimnames = list("T1", family_ids)),
    paternal_half_sib_loglik_matrix = matrix(c(9, 9), nrow = 1,
                                             dimnames = list("T1", family_ids)),
    maternal_half_sib_loglik_matrix = matrix(c(NA, NA), nrow = 1,
                                             dimnames = list("T1", family_ids))
  )
  resolved <- .resolution_gap("F1", 1L, hs_tie, context)
  expect_identical(resolved$argmax_member, "G1")
  expect_identical(resolved$argmax_hypothesis, "PHS")
  expect_equal(resolved$gap, 1, tolerance = 1e-12)

  # G1's FS column ties with the own PHS column: the FS column comes first, so
  # the winner is still G1 with label "FS".
  fs_tie <- hs_tie
  fs_tie$predictive_loglik_matrix <- matrix(c(10, 9), nrow = 1,
                                            dimnames = list("T1", family_ids))
  fs_tie$paternal_half_sib_loglik_matrix <- matrix(c(9, 3), nrow = 1,
                                                   dimnames = list("T1", family_ids))
  resolved_fs <- .resolution_gap("F1", 1L, fs_tie, context)
  expect_identical(resolved_fs$argmax_member, "G1")
  expect_identical(resolved_fs$argmax_hypothesis, "FS")
  expect_equal(resolved_fs$gap, 1, tolerance = 1e-12)
})

test_that("NA evidence on the other members no longer forces an infinite gap", {
  family_ids <- c("F1", "G1")
  context <- list(
    parent_id = c(F1 = "S1", G1 = NA_character_),
    role = c(F1 = "sire", G1 = NA_character_),
    sire_id = c(F1 = "S1", G1 = "S1"),
    dam_id = c(F1 = NA_character_, G1 = NA_character_),
    level = c(F1 = "confirmed", G1 = "confirmed")
  )
  predictive <- list(
    predictive_loglik_matrix = matrix(c(10, NA), nrow = 1,
                                      dimnames = list("T1", family_ids)),
    paternal_half_sib_loglik_matrix = matrix(c(8, NA), nrow = 1,
                                             dimnames = list("T1", family_ids)),
    maternal_half_sib_loglik_matrix = matrix(c(NA, NA), nrow = 1,
                                             dimnames = list("T1", family_ids))
  )
  resolved <- .resolution_gap("F1", 1L, predictive, context)
  # Both G1 columns are NA => -Inf. Looking only at other members would give
  # best = -Inf, gap = +Inf, and the caller's `gap < tau` would be FALSE,
  # quietly releasing the individual; with own PHS (8) included the gap is
  # finite and the individual falls back into the range the threshold can stop.
  # The assertion here is "no longer Inf", not a rejection decision -- whether to
  # reject is decided by tau at the call site.
  expect_identical(resolved$argmax_member, "F1")
  expect_identical(resolved$argmax_hypothesis, "PHS")
  expect_true(is.finite(resolved$gap))
  expect_equal(resolved$gap, 2, tolerance = 1e-12)
})

test_that("a Mendelian-conflicting individual at error_rate = 0 is rejected, not released", {
  # Minimal version of the probes gap-probe3-conflict.R and diag-length.R,
  # going through the public assign_families(). At error_rate = 0 the emission
  # degenerates to the identity matrix, so only a Mendelian conflict makes the
  # observation probability exactly 0 and pushes the gap to non-finite
  # (`-Inf - (-Inf)` gives NaN). The assertion here is about the **public
  # result**: this row must not be released. It deliberately does not pin the
  # exact combination of reject_reason, nor which of NaN / -Inf occurs -- both
  # are "this row cannot be evaluated", and if the rule is later tightened to
  # reject all non-finite cases, this case should still pass.
  scenario <- .resolution_shared_dam_sim()
  hom <- which(scenario$founders["D1", ] == 0L)
  expect_gte(length(hom), 1L)

  conflict <- scenario$genotype["POLL_TST1", , drop = FALSE]
  conflict[1, hom[[1L]]] <- 2L # a 0/0 parent cannot produce 2/2
  rownames(conflict) <- "CONFLICT1"
  scenario$genotype <- rbind(scenario$genotype, conflict)
  scenario$test_ids <- c(scenario$test_ids, "CONFLICT1")

  result <- suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    reference_policy = "none",
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE),
    population_af = scenario$population_af,
    error_rate = 0,
    backend = "R"
  ))
  row <- result$assignment[
    match("CONFLICT1", result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_identical(nrow(row), 1L)
  # resolution_gap_log_bf is a documented return column of assign_families().
  expect_false(is.finite(row$resolution_gap_log_bf))
  expect_identical(row$status, "REJECT")
  expect_identical(row$assigned_family, "REJECT")
})
