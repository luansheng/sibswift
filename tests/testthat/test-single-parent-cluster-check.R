testthat::skip_on_cran()
# test-single-parent-cluster-check.R — 1P+1O cluster verification (design §6.4, 2026-08-02)
#
# Provisional single-parent single-reference-sibling families: assigned tests must
# co-cluster with the family's ref_check-safe reference sibling (`cluster_min_tests`), or be
# demoted to REJECT. The SINGLE_PARENT_DEGENERATE_EXEMPT annotation is
# annotation-only; `single_parent_cluster_check = FALSE` restores the
# pre-verification pipeline bit-for-bit.

.spc_child <- function(sire, dam, n, prefix, marker_ids) {
  if (n == 0L) {
    return(matrix(
      numeric(0), nrow = 0L, ncol = length(marker_ids),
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

# F1: ready 2P background family. F2: 1P+1O target (sire S2 genotyped, dam
# unsampled), one reference sibling plus n_true full-sib tests; optional same-sire
# half-sib tests (dam D3) contaminate the assigned pool.
.spc_sim <- function(seed = 21, n_markers = 300L, n_true = 4L, n_hs = 0L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("S1", "D1", "S2", "D2", "D3")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  genotype <- rbind(
    founders[c("S1", "D1", "S2"), ],
    .spc_child(founders["S1", ], founders["D1", ], 3L, "A_F1_", marker_ids),
    .spc_child(founders["S1", ], founders["D1", ], 3L, "T_F1_", marker_ids),
    .spc_child(founders["S2", ], founders["D2", ], 1L, "A_F2_", marker_ids),
    .spc_child(founders["S2", ], founders["D2", ], n_true, "T_F2_", marker_ids),
    .spc_child(founders["S2", ], founders["D3", ], n_hs, "T_H_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("S1", "S2"),
    dam_id = c("D1", NA_character_),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c(paste0("A_F1_", 1:3), "A_F2_1"),
    family_id = c(rep("F1", 3L), "F2"),
    weight = 1,
    stringsAsFactors = FALSE
  )
  test_ids <- c(
    paste0("T_F1_", 1:3),
    if (n_true > 0L) paste0("T_F2_", seq_len(n_true)),
    if (n_hs > 0L) paste0("T_H_", seq_len(n_hs))
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    population_af = af
  )
}

.spc_run <- function(sim, ..., control = list()) {
  ref_check <- suppressMessages(check_reference_records(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    population_af = sim$population_af,
    error_rate = 0.02,
    ref_sib_contamination = 0.02,
    min_effective_markers = 20L
  ))
  control <- utils::modifyList(
    list(ref_sib_contamination = 0.02, min_effective_markers = 20L),
    control
  )
  suppressMessages(assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
                     ref_sibs, test_ids = sim$test_ids, reference_check = ref_check,
                   population_af = sim$population_af, error_rate = 0.02, backend = "R", ...,
                   control = control))
}

test_that("assigned tests that co-cluster with the reference sibling stay assigned", {
  sim <- .spc_sim(n_true = 4L)
  result <- .spc_run(sim)
  asgn <- result$assignment
  rows <- asgn[asgn$individual_id %in% paste0("T_F2_", 1:4), ]

  expect_true(all(rows$status == "ASSIGNED"))
  expect_true(all(rows$assigned_family == "F2"))
  diagnostics <- result$single_parent_cluster
  expect_identical(diagnostics$n_target_families, 1L)
  expect_identical(diagnostics$n_demoted, 0L)
  expect_identical(diagnostics$families$outcome, "VERIFIED")
  expect_identical(diagnostics$families$n_kept, 4L)
})

test_that("fewer than cluster_min_tests assigned tests are demoted", {
  sim <- .spc_sim(n_true = 2L)
  result <- .spc_run(sim)
  asgn <- result$assignment
  rows <- asgn[asgn$individual_id %in% paste0("T_F2_", 1:2), ]

  expect_true(all(rows$status == "REJECT"))
  expect_true(all(rows$reject_reason == "single_parent_cluster_below_threshold;"))
  diagnostics <- result$single_parent_cluster
  expect_identical(diagnostics$n_demoted, 2L)
  expect_identical(diagnostics$families$outcome, "CLUSTER_TOO_SMALL")
})

test_that("same-sire half-sibs are pruned from the assigned pool", {
  sim <- .spc_sim(n_true = 4L, n_hs = 1L)
  result <- .spc_run(sim)
  asgn <- result$assignment

  true_rows <- asgn[asgn$individual_id %in% paste0("T_F2_", 1:4), ]
  expect_true(all(true_rows$status == "ASSIGNED"))
  hs_row <- asgn[asgn$individual_id == "T_H_1", ]
  expect_identical(hs_row$status, "REJECT")
  expect_identical(hs_row$reject_reason, "single_parent_cluster_below_threshold;")
  expect_identical(result$single_parent_cluster$families$n_demoted, 1L)
  expect_identical(result$single_parent_cluster$families$n_kept, 4L)
})

test_that("single_parent_cluster_check = FALSE restores the pre-verification pipeline", {
  sim <- .spc_sim(n_true = 2L)
  result_off <- .spc_run(
    sim,
    control = list(single_parent_cluster_check = FALSE)
  )
  asgn <- result_off$assignment

  expect_false("single_parent_cluster" %in% names(result_off))
  rows <- asgn[asgn$individual_id %in% paste0("T_F2_", 1:2), ]
  expect_true(all(rows$status == "ASSIGNED"))

  result_on <- .spc_run(sim)
  rows_on <- result_on$assignment[
    result_on$assignment$individual_id %in% paste0("T_F2_", 1:2),
  ]
  expect_true(all(rows_on$status == "REJECT"))
})

# Two SPC targets on one public run. `n_first` gives F2's true full-sib test
# count and `n_second` gives the added family's, so either family can be the
# one whose kept bindings the X-scope publication check later refuses. The
# ref_check sorts family IDs, so naming the added family `F10` puts it before F2 in
# the diagnostics table without touching the simulation.
.spc_scope_two_families <- function(n_first, n_second, other_family = "F3") {
  sim <- .spc_sim(n_true = n_first)
  other <- .spc_sim(seed = 23L, n_true = n_second)
  selected <- c("S2", "A_F2_1", paste0("T_F2_", seq_len(n_second)))
  added <- other$genotype[selected, , drop = FALSE]
  rownames(added) <- c(
    "S3", paste0("A_", other_family, "_1"),
    paste0("T_", other_family, "_", seq_len(n_second))
  )
  sim$genotype <- rbind(sim$genotype, added)
  sim$parents <- rbind(
    sim$parents,
    data.frame(
      family_id = other_family, sire_id = "S3", dam_id = NA_character_
    )
  )
  sim$ref_sibs <- rbind(
    sim$ref_sibs,
    data.frame(
      individual_id = paste0("A_", other_family, "_1"),
      family_id = other_family, weight = 1
    )
  )
  set.seed(31415)
  sim$genotype <- rbind(
    sim$genotype,
    D_EXTRA = stats::rbinom(ncol(sim$genotype), 2L, sim$population_af)
  )
  sim$test_ids <- c(
    paste0("T_F2_", seq_len(n_first)),
    paste0("T_", other_family, "_", seq_len(n_second)),
    paste0("T_F1_", 1:3)
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c("S1", "S2", "S3", "D1", "D_EXTRA"),
      role = c("SIRE", "SIRE", "SIRE", "DAM", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = sim$genotype
  )
  list(sim = sim, catalog = catalog)
}

.spc_scope_run <- function(fixture) {
  sim <- fixture$sim
  withr::with_options(
    list(
      sibswift.x_scope = "screened",
      sibswift.x_screen_top = 1L,
      sibswift.x_screen_slack = 0,
      sibswift.x_expand = 10L,
      sibswift.x_expand_rounds = 1L,
      sibswift.x_expand_pairs = 24
    ),
    suppressMessages(assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
                       ref_sibs, test_ids = sim$test_ids, population_af = sim$population_af,
                     candidate_parents = fixture$catalog, error_rate = 0.02, backend = "cpp",
                     control = list(ref_sib_contamination = 0.02, min_effective_markers = 20L,
                       cluster_self_only = FALSE, single_parent_cluster_check = TRUE)))
  )
}

test_that("X-scope refusals revise the SPC family outcome and overall total", {
  cases <- list(
    list(label = "refused second row", n_first = 2L, n_second = 4L,
         other_family = "F3", refused = "F3", order = c("F2", "F3")),
    list(label = "refused first row", n_first = 4L, n_second = 2L,
         other_family = "F3", refused = "F2", order = c("F2", "F3")),
    list(label = "reversed family order", n_first = 4L, n_second = 2L,
         other_family = "F10", refused = "F2", order = c("F10", "F2"))
  )
  for (case in cases) {
    fixture <- .spc_scope_two_families(
      case$n_first, case$n_second, other_family = case$other_family
    )
    result <- .spc_scope_run(fixture)
    diagnostics <- result$single_parent_cluster
    families <- diagnostics$families
    keep <- families$family_id %in% case$refused
    other <- !keep

    expect_identical(families$family_id, case$order, info = case$label)
    expect_identical(families$n_kept[keep], 0L, info = case$label)
    expect_identical(
      families$outcome[keep], "REFUSED_BY_X_SCOPE", info = case$label
    )
    expect_identical(
      families$outcome[other], "CLUSTER_TOO_SMALL", info = case$label
    )
    expect_true(all(
      families$n_pool == families$n_kept + families$n_demoted
    ), info = case$label)
    # The overall total follows the family rows, including X refusals.
    expect_identical(
      diagnostics$n_demoted, sum(families$n_demoted), info = case$label
    )
    expect_identical(diagnostics$n_demoted, 6L, info = case$label)
    expect_true(all(
      diagnostics$refused_members$family_id == case$refused
    ), info = case$label)
    expect_identical(
      nrow(diagnostics$refused_members), 4L, info = case$label
    )
    expect_true(all(result$assignment$status == "REJECT"), info = case$label)
  }
})

test_that("SPC reconciliation indexes the outcome through the refused family", {
  tier <- list(diagnostics = list(
    enabled = TRUE,
    n_target_families = 2L,
    n_demoted = 2L,
    families = data.frame(
      family_id = c("F2", "F3"),
      outcome = c("VERIFIED", "CLUSTER_TOO_SMALL"),
      n_pool = c(4L, 2L),
      n_kept = c(4L, 0L),
      n_demoted = c(0L, 2L),
      cluster_gap_log_bf = c(30, NA_real_),
      min_member_cavity_log_bf = c(10, NA_real_),
      stringsAsFactors = FALSE
    )
  ))
  out <- .x_reconcile_spc(tier, paste0("T_F2_", 1:4), rep("F2", 4L))
  expect_identical(
    out$diagnostics$families$outcome,
    c("REFUSED_BY_X_SCOPE", "CLUSTER_TOO_SMALL")
  )
  expect_identical(out$diagnostics$n_demoted, 6L)

  reversed <- tier
  reversed$diagnostics$families <- tier$diagnostics$families[c(2L, 1L), ]
  conflict <- .x_reconcile_spc(
    tier, paste0("T_F2_", 1:4), rep("F2", 4L), "CONFLICT_EXCESS"
  )
  expect_identical(
    conflict$diagnostics$families$outcome[[1L]],
    "CONFLICT_EXCESS"
  )
  expect_true(all(conflict$diagnostics$refused_members$outcome == "CONFLICT_EXCESS"))

  out <- .x_reconcile_spc(reversed, paste0("T_F2_", 1:4), rep("F2", 4L))
  expect_identical(
    out$diagnostics$families$outcome,
    c("CLUSTER_TOO_SMALL", "REFUSED_BY_X_SCOPE")
  )
  expect_identical(out$diagnostics$n_demoted, 6L)
})

test_that("1P+kO (k >= 2) families are not targets of the verification", {
  set.seed(31)
  n_markers <- 300L
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founders <- matrix(
    stats::rbinom(5L * n_markers, 2L, af),
    nrow = 5L,
    dimnames = list(c("S1", "D1", "S2", "D2", "D3"), marker_ids)
  )
  genotype <- rbind(
    founders[c("S1", "D1", "S2"), ],
    .spc_child(founders["S1", ], founders["D1", ], 3L, "A_F1_", marker_ids),
    .spc_child(founders["S1", ], founders["D1", ], 3L, "T_F1_", marker_ids),
    .spc_child(founders["S2", ], founders["D2", ], 2L, "A_F2_", marker_ids),
    .spc_child(founders["S2", ], founders["D2", ], 2L, "T_F2_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  sim <- list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F1", "F2"),
      sire_id = c("S1", "S2"),
      dam_id = c("D1", NA_character_),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c(paste0("A_F1_", 1:3), paste0("A_F2_", 1:2)),
      family_id = c(rep("F1", 3L), rep("F2", 2L)),
      weight = 1,
      stringsAsFactors = FALSE
    ),
    test_ids = c(paste0("T_F1_", 1:3), paste0("T_F2_", 1:2)),
    population_af = af
  )
  result <- .spc_run(sim)
  asgn <- result$assignment

  expect_identical(result$single_parent_cluster$n_target_families, 0L)
  rows <- asgn[asgn$individual_id %in% paste0("T_F2_", 1:2), ]
  expect_true(all(rows$status == "ASSIGNED"))
})
