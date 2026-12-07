testthat::skip_on_cran()
# test-latent-parent-node.R — Latent-parent (L) node Static v1 (design §4.6.2)
#
# An L node is built per 0P family from the frozen reference check's
# PROVISIONAL_PARENT_PAIR when exactly one parent is typed and the corrected
# BF is positive: the known parent plus the 0P family's scoring reference siblings form
# a 1P+kO family model (the other side marginalised by the frozen population
# prior). The node joins top-k competition, but a winning L node can only
# surface a provisional assignment bound to its 0P family
# (`assigned_node_type = "latent_parent"`), enters the shared-parent
# resolution set on both sides, and never supplies topology exemptions.

.latent_child <- function(sire, dam, n, prefix, marker_ids) {
  out <- t(vapply(seq_len(n), function(i) {
    stats::rbinom(length(marker_ids), 1L, sire / 2) +
      stats::rbinom(length(marker_ids), 1L, dam / 2)
  }, numeric(length(marker_ids))))
  rownames(out) <- paste0(prefix, seq_len(n))
  colnames(out) <- marker_ids
  out
}

# F0 is a 0P+3O sibling cluster (dam D_TRUE, sire U_S0 unsampled); T_F0 are
# further offspring of the same pair. D_TRUE is only in the candidate
# catalog, never in `parents`.
.latent_sim <- function(seed = 7, n_markers = 200L, with_f1 = FALSE) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  founder_ids <- c("D_TRUE", "U_S0", "U1", "U3", "D_DECOY1", "D_DECOY2", "D_DECOY3")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  genotype <- rbind(
    founders[c("D_TRUE", "D_DECOY1", "D_DECOY2", "D_DECOY3"), ],
    .latent_child(founders["U_S0", ], founders["D_TRUE", ], 3L, "A_F0_", marker_ids),
    .latent_child(founders["U_S0", ], founders["D_TRUE", ], 3L, "T_F0_", marker_ids)
  )
  ref_sibs <- data.frame(
    individual_id = paste0("A_F0_", 1:3),
    family_id = "F0",
    weight = 1,
    stringsAsFactors = FALSE
  )
  parents <- NULL
  test_ids <- paste0("T_F0_", 1:3)
  if (with_f1) {
    genotype <- rbind(
      genotype,
      .latent_child(founders["U1", ], founders["D_TRUE", ], 3L, "A_F1_", marker_ids),
      .latent_child(founders["U1", ], founders["D_TRUE", ], 3L, "T_F1_", marker_ids),
      .latent_child(founders["U3", ], founders["D_TRUE", ], 3L, "POLL_", marker_ids)
    )
    ref_sibs <- rbind(
      ref_sibs,
      data.frame(
        individual_id = paste0("A_F1_", 1:3),
        family_id = "F1",
        weight = 1,
        stringsAsFactors = FALSE
      )
    )
    parents <- data.frame(
      family_id = c("F0", "F1"),
      sire_id = c(NA_character_, NA_character_),
      dam_id = c(NA_character_, "D_TRUE"),
      stringsAsFactors = FALSE
    )
    test_ids <- c(test_ids, paste0("T_F1_", 1:3), paste0("POLL_", 1:3))
  }
  storage.mode(genotype) <- "numeric"
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("D_TRUE", "D_DECOY1", "D_DECOY2", "D_DECOY3"),
      role = rep("DAM", 4L),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    catalog = catalog,
    test_ids = test_ids,
    population_af = af,
    founders = founders
  )
}

.latent_assign <- function(sim, ..., error_rate = 0.05, candidate_parents = sim$catalog,
                           mating_system = NULL, control = list()) {
  control <- utils::modifyList(
    list(
      ref_sib_contamination = 0.05, min_effective_markers = 20L,
      store_full_matrices = TRUE
    ),
    control
  )
  suppressMessages(assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
                     ref_sibs, test_ids = sim$test_ids, candidate_parents = candidate_parents,
                   population_af = sim$population_af, error_rate = error_rate, mating_system = mating_system,
                   backend = "R", ..., control = control))
}

test_that("a 0P+3O family with the true dam in the catalog yields one L node", {
  sim <- .latent_sim()
  result <- .latent_assign(sim)

  nodes <- result$latent_parent_nodes
  expect_identical(nrow(nodes), 1L)
  expect_identical(nodes$node_id, "LATENT:F0")
  expect_identical(nodes$family_id, "F0")
  expect_identical(nodes$known_role, "dam")
  expect_identical(nodes$known_parent_id, "D_TRUE")
  expect_gt(nodes$corrected_log_bf, 0)
  expect_identical(nodes$n_ref_sibs, 3L)
  expect_identical(result$params$n_latent_parent_nodes, 1L)
  expect_true("LATENT:F0" %in% colnames(result$score_matrix))
  expect_true("LATENT:F0" %in% colnames(result$predictive_loglik_matrix))
  expect_true("LATENT:F0" %in% colnames(result$relation_gap_matrix))
  expect_identical(
    result$reference_family_table$status[
      result$reference_family_table$family_id == "LATENT:F0"
    ],
    "LATENT_PARENT_NODE"
  )
  expect_identical(
    result$mode_table$mode[result$mode_table$family_id == "LATENT:F0"],
    "duo_ref_sib"
  )

  no_catalog <- .latent_assign(sim, candidate_parents = NULL)
  expect_false("LATENT:F0" %in% colnames(no_catalog$score_matrix))
  expect_null(no_catalog$latent_parent_nodes)
})

test_that("an L node survives when its 0P+2O source family stays out of scoring (R3f)", {
  sim <- .latent_sim(with_f1 = TRUE)
  # R3f (option B): the 0P+2O source family never enters provisional scoring,
  # but the L node bound to it reads the safe raw reference siblings with ref_check trust
  # weights and keeps its provisional assignment channel.
  sim$ref_sibs <- sim$ref_sibs[
    sim$ref_sibs$individual_id != "A_F0_3", ,
    drop = FALSE
  ]
  result <- .latent_assign(sim)

  expect_false("F0" %in% result$reference_family_table$family_id)
  nodes <- result$latent_parent_nodes
  expect_identical(nodes$node_id, "LATENT:F0")
  expect_identical(nodes$family_id, "F0")
  expect_identical(nodes$known_parent_id, "D_TRUE")
  expect_gt(nodes$corrected_log_bf, 0)
  expect_identical(nodes$n_ref_sibs, 2L)
  assigned <- result$assignment[
    result$assignment$individual_id %in% paste0("T_F0_", 1:3), ,
    drop = FALSE
  ]
  expect_true(all(assigned$status == "ASSIGNED"))
  expect_true(all(assigned$assigned_family == "F0"))
  expect_true(all(assigned$assigned_node_type == "latent_parent"))
  expect_true(all(assigned$top1_family == "LATENT:F0"))
})

test_that("the L node is numerically the 1P+kO family model of the reference check pair", {
  sim <- .latent_sim()
  result <- .latent_assign(sim)

  direct <- .family_predictive_scores(
    genotype = sim$genotype,
    parents = list("LATENT:F0" = list(
      family_id = "LATENT:F0",
      sire_id = NA_character_,
      dam_id = "D_TRUE",
      sire_geno = NULL,
      dam_geno = sim$genotype["D_TRUE", ]
    )),
    ref_sibs = data.frame(
      individual_id = paste0("A_F0_", 1:3),
      family_id = "LATENT:F0",
      weight = 1,
      stringsAsFactors = FALSE
    ),
    test_ids = sim$test_ids,
    error_rate = 0.05,
    population_af = sim$population_af,
    ref_sib_contamination = 0.05,
    backend = "R"
  )
  expect_identical(
    unname(result$predictive_loglik_matrix[, "LATENT:F0"]),
    unname(direct$predictive_loglik_matrix[, "LATENT:F0"])
  )
  expect_identical(
    unname(result$conditional_score_matrix[, "LATENT:F0"]),
    unname(direct$log_bf_matrix[, "LATENT:F0"])
  )
  expect_identical(
    unname(result$maternal_half_sib_loglik_matrix[, "LATENT:F0"]),
    unname(direct$maternal_half_sib_loglik_matrix[, "LATENT:F0"])
  )
  expect_identical(
    unname(result$effective_marker_count[, "LATENT:F0"]),
    unname(direct$effective_marker_count[, "LATENT:F0"])
  )
})

test_that("true offspring of the provisional pair get a provisional L assignment", {
  sim <- .latent_sim()
  result <- .latent_assign(sim)
  rows <- result$assignment[
    match(paste0("T_F0_", 1:3), result$assignment$individual_id),
    ,
    drop = FALSE
  ]

  expect_true(all(rows$status == "ASSIGNED"))
  expect_true(all(rows$assigned_family == "F0"))
  expect_true(all(rows$top1_family == "LATENT:F0"))
  expect_true(all(rows$assigned_node_type == "latent_parent"))
  expect_true(all(
    rows$relation_gate_scope == "SINGLE_PARENT_DEGENERATE_EXEMPT"
  ))
  expect_true(all(rows$reject_reason == ""))
  expect_true(all(grepl(
    "latent_parent:dam=D_TRUE",
    rows$shared_parent_annotation,
    fixed = TRUE
  )))
  expect_true(all(grepl(
    "provisional_level=PROVISIONAL_PARENT_PAIR",
    rows$shared_parent_annotation,
    fixed = TRUE
  )))
  expect_true(all(rows$reference_family_status == "LATENT_PARENT_NODE"))
  expect_true(all(rows$best_mode == "duo+ref_sib"))
  expect_true(all(rows$top1_log_bf >= result$params$tau_known_bf))
  expect_true(all(is.na(rows$resolution_gap_log_bf)))
})

test_that("latent assignments review their known parent after final binding", {
  sim <- .latent_sim(n_markers = 2000L, with_f1 = TRUE)
  ids <- paste0("T_F0_", 1:3)
  baseline <- .latent_assign(sim, error_rate = 0.01)
  rows <- baseline$assignment[match(ids, baseline$assignment$individual_id), ]
  expect_true(all(rows$assigned_node_type == "latent_parent"))
  homozygous <- which(sim$genotype["D_TRUE", ] %in% c(0, 2))[seq_len(60L)]
  for (id in ids) {
    sim$genotype[id, homozygous] <- 2 - sim$genotype["D_TRUE", homozygous]
  }
  parents <- list()
  latent_competition <- list(nodes = baseline$latent_parent_nodes)
  review <- function(action) {
    .registered_conflict_review(
      baseline$assignment, sim$genotype, parents, sim$population_af, 0.01,
      20L, action, latent_competition = latent_competition
    )$assignment
  }

  flagged <- review("flag")
  rows <- flagged[match(ids, flagged$individual_id), ]
  expect_true(all(rows$status == "ASSIGNED"))
  expect_true(all(rows$conflict_flag))
  expect_true(all(rows$review_reason == "CONFLICT_EXCESS"))
  expect_true(all(is.finite(rows$conflict_tail_p)))

  strict <- review("reject")
  rows <- strict[match(ids, strict$individual_id), ]
  expect_true(all(rows$status == "REJECT"))
  expect_true(all(grepl("conflict_too_high;", rows$reject_reason, fixed = TRUE)))
})

test_that("an L node indistinguishable from a shared-dam 1P family rejects as shared_parent_unresolved", {
  sim <- .latent_sim(with_f1 = TRUE)
  reuse <- list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  result <- .latent_assign(sim, mating_system = reuse)
  rows <- result$assignment[
    match(paste0("POLL_", 1:3), result$assignment$individual_id),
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
  expect_true(all(grepl(
    "shared_parent_unresolved:",
    rows$shared_parent_annotation,
    fixed = TRUE
  )))
  expect_true(all(grepl("D_TRUE", rows$shared_parent_annotation, fixed = TRUE)))
  expect_true(all(
    rows$top1_family %in% c("F1", "LATENT:F0")
  ))
  expect_true(all(rows$resolution_gap_log_bf < result$params$tau_resolution_bf))

  l_rows <- rows[rows$top1_family == "LATENT:F0", , drop = FALSE]
  if (nrow(l_rows) > 0L) {
    expect_true(all(l_rows$assigned_node_type == "latent_parent"))
    expect_true(all(grepl(
      "latent_parent:dam=D_TRUE",
      l_rows$shared_parent_annotation,
      fixed = TRUE
    )))
  }

  without_check <- .latent_assign(
    sim,
    mating_system = reuse,
    control = list(tau_resolution_bf = -Inf)
  )
  expect_false(any(grepl(
    "shared_parent_unresolved;",
    without_check$assignment$reject_reason[
      without_check$assignment$individual_id %in% paste0("POLL_", 1:3)
    ],
    fixed = TRUE
  )))
})

test_that("L nodes never supply topology exemptions to themselves or others", {
  sim <- .latent_sim(with_f1 = TRUE)
  reuse <- list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  result <- .latent_assign(sim, mating_system = reuse)
  baseline <- .latent_assign(
    sim,
    candidate_parents = NULL,
    mating_system = reuse
  )

  f1_fields <- c(
    "status", "assigned_family", "reject_reason", "relation_gap_log_bf",
    "top_alternative_relationship", "top_alternative_family",
    "assigned_node_type", "relation_gate_scope"
  )
  t_f1 <- paste0("T_F1_", 1:3)
  new_rows <- result$assignment[
    match(t_f1, result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  old_rows <- baseline$assignment[
    match(t_f1, baseline$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_identical(new_rows[, f1_fields], old_rows[, f1_fields])
  expect_true(all(new_rows$status == "ASSIGNED"))
  expect_true(all(new_rows$assigned_family == "F1"))

  # The shared dam is a provisional edge: MHS via D_TRUE stays in the L
  # node's own alternative set instead of being exempted.
  poll <- result$assignment[
    match(paste0("POLL_", 1:3), result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  l_top <- poll[poll$top1_family == "LATENT:F0", , drop = FALSE]
  if (nrow(l_top) > 0L) {
    expect_true(all(l_top$top_alternative_relationship == "MHS"))
    expect_true(all(l_top$top_alternative_family == "F1"))
  }

  topology <- .relationship_topology(
    family_ids = c("F0", "F1"),
    mode_table = data.frame(
      family_id = c("F0", "F1"),
      has_sire = c(FALSE, FALSE),
      has_dam = c(FALSE, TRUE),
      n_known_parents = c(0L, 1L),
      n_ref_sibs = c(3L, 3L),
      mode = c("ref_sib_only", "duo_ref_sib"),
      stringsAsFactors = FALSE
    ),
    parent_entries = .normalize_parents(sim$parents, sim$genotype),
    mating_system = reuse
  )
  expect_true(!any(topology$mhs_topo_exempt))
  expect_true(!any(topology$phs_topo_exempt))
})

test_that("default and reuse arms keep non-L behaviour bitwise consistent", {
  sim <- .latent_sim(with_f1 = TRUE)
  reuse <- list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)

  default_run <- .latent_assign(sim, mating_system = NULL)
  disabled_run <- .latent_assign(
    sim,
    mating_system = NULL,
    control = list(tau_resolution_bf = -Inf)
  )
  expect_identical(default_run$assignment, disabled_run$assignment)
  expect_identical(default_run$topk, disabled_run$topk)
  expect_true(all(is.na(default_run$assignment$resolution_gap_log_bf)))

  t_f0 <- default_run$assignment[
    match(paste0("T_F0_", 1:3), default_run$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(t_f0$status == "ASSIGNED"))
  expect_true(all(t_f0$top1_family == "LATENT:F0"))
  expect_true(all(t_f0$assigned_node_type == "latent_parent"))

  # Registered-family winners do not change when the L node joins.
  no_l <- .latent_assign(sim, candidate_parents = NULL, mating_system = NULL)
  t_f1 <- paste0("T_F1_", 1:3)
  new_rows <- default_run$assignment[
    match(t_f1, default_run$assignment$individual_id),
    ,
    drop = FALSE
  ]
  old_rows <- no_l$assignment[
    match(t_f1, no_l$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_identical(new_rows$status, old_rows$status)
  expect_identical(new_rows$assigned_family, old_rows$assigned_family)
  expect_identical(new_rows$reject_reason, old_rows$reject_reason)
  expect_true(all(new_rows$assigned_node_type == "registered_cross"))
})

test_that("L nodes join the resolution context on both sides", {
  sim <- .latent_sim(with_f1 = TRUE)
  nodes <- data.frame(
    node_id = "LATENT:F0",
    family_id = "F0",
    known_role = "dam",
    known_parent_id = "D_TRUE",
    corrected_log_bf = 10,
    conflict_rate = 0,
    n_examined = 4L,
    n_ref_sibs = 3L,
    stringsAsFactors = FALSE
  )
  context <- .resolution_context(
    family_ids = c("F1", "LATENT:F0"),
    parent_entries = .normalize_parents(sim$parents, sim$genotype),
    resolution_parent_id = c(F1 = "D_TRUE", "LATENT:F0" = "D_TRUE"),
    resolution_role = c(F1 = "dam", "LATENT:F0" = "dam"),
    latent_nodes = nodes
  )
  expect_identical(unname(context$dam_id), c("D_TRUE", "D_TRUE"))
  expect_identical(unname(context$level), c("provisional", "provisional"))

  gap <- .resolution_gap(
    "LATENT:F0",
    1L,
    list(
      predictive_loglik_matrix = matrix(
        c(8, 10),
        nrow = 1,
        dimnames = list("T1", c("F1", "LATENT:F0"))
      ),
      paternal_half_sib_loglik_matrix = matrix(
        c(NA, NA),
        nrow = 1,
        dimnames = list("T1", c("F1", "LATENT:F0"))
      ),
      maternal_half_sib_loglik_matrix = matrix(
        c(9.5, NA),
        nrow = 1,
        dimnames = list("T1", c("F1", "LATENT:F0"))
      )
    ),
    context
  )
  expect_identical(gap$members, "F1")
  expect_identical(gap$parent_id, "D_TRUE")
  expect_identical(gap$role, "dam")
  expect_equal(gap$gap, 0.5, tolerance = 1e-12)

  f1_gap <- .resolution_gap(
    "F1",
    1L,
    list(
      predictive_loglik_matrix = matrix(
        c(10, 12),
        nrow = 1,
        dimnames = list("T1", c("F1", "LATENT:F0"))
      ),
      paternal_half_sib_loglik_matrix = matrix(
        c(NA, NA),
        nrow = 1,
        dimnames = list("T1", c("F1", "LATENT:F0"))
      ),
      maternal_half_sib_loglik_matrix = matrix(
        c(NA, 11),
        nrow = 1,
        dimnames = list("T1", c("F1", "LATENT:F0"))
      )
    ),
    context
  )
  expect_identical(f1_gap$members, "LATENT:F0")
  expect_equal(f1_gap$gap, -2, tolerance = 1e-12)
})

test_that("only exactly-one-sided positive provisional pairs become L nodes", {
  pairs <- data.frame(
    family_id = c("F_OK", "F_BOTH", "F_NEG", "F_NONE", "F_II", "F_SIRE"),
    status = c(
      "PROVISIONAL_PARENT_PAIR", "PROVISIONAL_PARENT_PAIR",
      "PROVISIONAL_PARENT_PAIR", "PROVISIONAL_PARENT_PAIR",
      "INSUFFICIENT_INFORMATION", "PROVISIONAL_PARENT_PAIR"
    ),
    sire_id = c(NA, "S1", NA, NA, NA, "S9"),
    dam_id = c("D1", "D2", "D3", NA, NA, NA),
    best_vs_second_log_bf = c(10, 10, 10, 10, NA, 7),
    multiplicity_penalty_log_bf = c(1, 1, 1, 1, NA, 1),
    corrected_log_bf = c(9, 9, -0.5, 9, NA, 6),
    conflict_rate = c(0, 0, 0, NA, NA, 0.01),
    n_examined = c(4L, 4L, 4L, 4L, 0L, 4L),
    candidate_truncated = FALSE,
    stringsAsFactors = FALSE
  )
  nodes <- .latent_node_table(pairs)
  expect_identical(nodes$node_id, c("LATENT:F_OK", "LATENT:F_SIRE"))
  expect_identical(nodes$known_role, c("dam", "sire"))
  expect_identical(nodes$known_parent_id, c("D1", "S9"))
  expect_identical(.latent_node_table(NULL)$node_id, character(0))
})

test_that("the L node and its source 0P family form one equivalence class", {
  sim <- .latent_sim()
  result <- .latent_assign(sim)
  rft <- as.data.frame(result$reference_family_table)
  source_row <- rft[rft$family_id == "F0", , drop = FALSE]
  latent_row <- rft[rft$family_id == "LATENT:F0", , drop = FALSE]
  expect_identical(latent_row$equivalence_id, source_row$equivalence_id)
  expect_identical(latent_row$equivalence_set, source_row$equivalence_set)

  rows <- result$assignment[
    match(paste0("T_F0_", 1:3), result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(is.na(rows$top2_family) | rows$top2_family != "F0"))
})

test_that("a weak provisional dam cannot cannibalise the 0P cluster assignment", {
  set.seed(11)
  n_markers <- 200L
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  names(af) <- marker_ids
  make_child <- function(sire, dam) {
    rbinom(n_markers, 1, sire / 2) + rbinom(n_markers, 1, dam / 2)
  }
  weak_dam_true <- rbinom(n_markers, 2, af)
  weak_dam <- weak_dam_true
  weak_dam[sample(seq_len(n_markers), 180L)] <- NA_integer_
  u_sire <- rbinom(n_markers, 2, af)
  decoys <- t(vapply(seq_len(3L), function(i) {
    rbinom(n_markers, 2, af)
  }, numeric(n_markers)))
  genotype <- rbind(
    D_WEAK = weak_dam,
    decoys,
    A1 = make_child(u_sire, weak_dam_true),
    A2 = make_child(u_sire, weak_dam_true),
    A3 = make_child(u_sire, weak_dam_true),
    T1 = make_child(u_sire, weak_dam_true),
    T2 = make_child(u_sire, weak_dam_true),
    T3 = make_child(u_sire, weak_dam_true)
  )
  rownames(genotype)[2:4] <- paste0("D_DECOY", 1:3)
  colnames(genotype) <- marker_ids
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2", "A3"),
    family_id = "F0",
    weight = 1,
    stringsAsFactors = FALSE
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("D_WEAK", paste0("D_DECOY", 1:3)),
      role = rep("DAM", 4L),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  result <- suppressMessages(assign_families(genotype = genotype, parents = NULL, ref_sibs = ref_sibs,
                               test_ids = c("T1", "T2", "T3"), candidate_parents = catalog, population_af = af,
                               error_rate = 0.05, mating_system = list(allow_sire_reuse = TRUE,
                                 allow_dam_reuse = TRUE), backend = "R", control = list(
                                 ref_sib_contamination = 0.05, min_effective_markers = 20L)))
  expect_identical(result$latent_parent_nodes$node_id, "LATENT:F0")
  rows <- result$assignment
  expect_true(all(rows$status == "ASSIGNED"))
  expect_true(all(rows$assigned_family == "F0"))
  expect_true(all(rows$assigned_node_type == "latent_parent"))
  expect_true(all(!grepl(
    "insufficient_gap;",
    rows$reject_reason,
    fixed = TRUE
  )))
  expect_true(all(!grepl(
    "other_family_like;",
    rows$reject_reason,
    fixed = TRUE
  )))
})

.latent_relation_fixture <- function(latent_fs = c(140, 130)) {
  latent_ids <- c("LATENT:F0", "LATENT:F2")
  family_ids <- c("F0", "R1", "X1", latent_ids)
  predictive <- list(
    predictive_loglik_matrix = matrix(
      c(50, 100, 110),
      nrow = 1L,
      dimnames = list("T1", c("F0", "R1", "X1"))
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(1, 2, 3),
      nrow = 1L,
      dimnames = list("T1", c("F0", "R1", "X1"))
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(2, 2, 4),
      nrow = 1L,
      dimnames = list("T1", c("F0", "R1", "X1"))
    ),
    background_loglik = c(T1 = 0),
    node_type = c(
      F0 = "registered_cross",
      R1 = "registered_cross",
      X1 = "new_mating_candidate"
    )
  )
  latent_scores <- list(
    predictive_loglik_matrix = matrix(
      latent_fs,
      nrow = 1L,
      dimnames = list("T1", latent_ids)
    ),
    paternal_half_sib_loglik_matrix = matrix(
      c(20, 30),
      nrow = 1L,
      dimnames = list("T1", latent_ids)
    ),
    maternal_half_sib_loglik_matrix = matrix(
      c(25, 6),
      nrow = 1L,
      dimnames = list("T1", latent_ids)
    )
  )
  nodes <- data.frame(
    node_id = latent_ids,
    family_id = c("F0", "F2"),
    known_role = c("dam", "sire"),
    known_parent_id = c("D0", "S2"),
    corrected_log_bf = 3,
    conflict_rate = 0,
    n_examined = 4L,
    n_ref_sibs = 3L,
    stringsAsFactors = FALSE
  )
  mode_table <- data.frame(
    family_id = family_ids,
    has_sire = c(TRUE, TRUE, TRUE, FALSE, TRUE),
    has_dam = c(TRUE, TRUE, TRUE, TRUE, FALSE),
    n_known_parents = c(2L, 2L, 2L, 1L, 1L),
    n_ref_sibs = c(3L, 3L, 0L, 3L, 3L),
    stringsAsFactors = FALSE
  )
  reference_family_table <- data.frame(
    family_id = family_ids,
    equivalence_id = c("EQ0", "EQR", "EQX", "EQ0", "EQ2"),
    stringsAsFactors = FALSE
  )
  x_state <- list(
    x_ids = "X1",
    phs_max = 3,
    phs_candidate = 1L,
    phs_count = 1L,
    mhs_max = 4,
    mhs_candidate = 1L,
    mhs_count = 1L,
    fs_max = 110,
    fs_candidate = 1L,
    fs_count = 1L
  )
  bounded_predictive <- predictive
  bounded_predictive$predictive_loglik_matrix <-
    predictive$predictive_loglik_matrix[, c("F0", "R1"), drop = FALSE]
  bounded_predictive$paternal_half_sib_loglik_matrix <-
    predictive$paternal_half_sib_loglik_matrix[, c("F0", "R1"), drop = FALSE]
  bounded_predictive$maternal_half_sib_loglik_matrix <-
    predictive$maternal_half_sib_loglik_matrix[, c("F0", "R1"), drop = FALSE]

  function(include_named_fs, bounded = FALSE) {
    topology <- .relationship_topology(
      family_ids = family_ids,
      mode_table = mode_table,
      parent_entries = list(),
      mating_system = list(
        allow_sire_reuse = include_named_fs,
        allow_dam_reuse = include_named_fs
      )
    )
    .latent_alternative( # nolint: object_usage_linter.
      predictive = if (bounded) bounded_predictive else predictive,
      latent_scores = latent_scores,
      latent_nodes = nodes,
      include_named_fs = include_named_fs,
      x_state = if (bounded) x_state else NULL,
      topology = topology,
      family_ids = family_ids,
      reference_family_table = reference_family_table
    )
  }
}

test_that("R and L alternatives include other L half-sib hypotheses in both layouts", {
  run <- .latent_relation_fixture()
  full <- run(include_named_fs = FALSE)
  bounded <- run(include_named_fs = FALSE, bounded = TRUE)
  target_ids <- c("F0", "R1", "LATENT:F0", "LATENT:F2")

  expect_identical(full, bounded)
  expect_identical(colnames(full$alternative_loglik), target_ids)
  expect_identical(unname(full$alternative_loglik[1L, ]), c(30, 30, 30, 25))
  expect_identical(unname(full$relationship[1L, ]), c("PHS", "PHS", "PHS", "MHS"))
  expect_identical(
    unname(full$family_id[1L, ]),
    c("LATENT:F2", "LATENT:F2", "LATENT:F2", "LATENT:F0")
  )
  expect_identical(unname(full$relation_gap[1L, ]), c(20, 70, 110, 105))
})

test_that("named FS alternatives include other L nodes and exclude source equivalence", {
  run <- .latent_relation_fixture()
  full <- run(include_named_fs = TRUE)
  bounded <- run(include_named_fs = TRUE, bounded = TRUE)

  expect_identical(full, bounded)
  expect_identical(unname(full$alternative_loglik[1L, ]), c(130, 140, 130, 140))
  expect_identical(unname(full$relationship[1L, ]), rep("FS", 4L))
  expect_identical(
    unname(full$family_id[1L, ]),
    c("LATENT:F2", "LATENT:F0", "LATENT:F2", "LATENT:F0")
  )
  expect_identical(unname(full$relation_gap[1L, ]), c(-80, -40, 10, -10))
})

test_that("exact L ties retain original column order in both layouts", {
  run <- .latent_relation_fixture(latent_fs = c(140, 140))
  full <- run(include_named_fs = TRUE)
  bounded <- run(include_named_fs = TRUE, bounded = TRUE)

  expect_identical(full, bounded)
  expect_identical(unname(full$alternative_loglik[1L, ]), rep(140, 4L))
  expect_identical(
    unname(full$family_id[1L, ]),
    c("LATENT:F2", "LATENT:F0", "LATENT:F2", "LATENT:F0")
  )
})

.latent_two_relation_sim <- function() {
  set.seed(10204)
  n_markers <- 160L
  marker_ids <- paste0("M", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.3, 0.7)
  founder_ids <- c("D0", "D2", "S_R", "D_R", "U0", "U2", "D_DECOY", "S_DECOY")
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_markers, 2L, af),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  genotype <- rbind(
    founders[c("D0", "D2", "S_R", "D_R", "D_DECOY", "S_DECOY"), ],
    .latent_child(founders["U0", ], founders["D0", ], 3L, "A_F0_", marker_ids),
    .latent_child(founders["U0", ], founders["D2", ], 6L, "A_F2_", marker_ids),
    .latent_child(founders["S_R", ], founders["D_R", ], 3L, "A_R1_", marker_ids),
    .latent_child(founders["U0", ], founders["D0", ], 2L, "T_F0_", marker_ids),
    .latent_child(founders["U0", ], founders["D2", ], 2L, "T_F2_", marker_ids)
  )
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F0", "F2", "R1"),
    sire_id = NA_character_,
    dam_id = c(NA_character_, NA_character_, "D_R"),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c(
      paste0("A_F0_", 1:3),
      paste0("A_F2_", 1:6),
      paste0("A_R1_", 1:3)
    ),
    family_id = c(rep("F0", 3L), rep("F2", 6L), rep("R1", 3L)),
    weight = 1,
    stringsAsFactors = FALSE
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("D0", "D2", "D_R", "D_DECOY"),
      role = rep("DAM", 4L),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    catalog = catalog,
    population_af = af,
    test_ids = c(paste0("T_F0_", 1:2), paste0("T_F2_", 1:2)),
    registered_ids = c("F0", "F2", "R1")
  )
}

.latent_two_relation_assign <- function(sim, tau_relation_bf, store) {
  suppressMessages(assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
                     ref_sibs, test_ids = sim$test_ids, candidate_parents = sim$catalog,
                   population_af = sim$population_af, error_rate = 0.05, backend = "R", control = list(
                     ref_sib_contamination = 0.05, min_effective_markers = 20L, tau_known_bf = -
                     Inf, tau_gap_bf = -Inf, tau_relation_bf = tau_relation_bf, tau_resolution_bf = -
                     Inf, max_conflict = 1, store_full_matrices = store)))
}

test_that("a threshold between old and new L gaps changes public assignment in both layouts", {
  sim <- .latent_two_relation_sim()
  full <- .latent_two_relation_assign(sim, -Inf, store = TRUE)
  bounded <- .latent_two_relation_assign(sim, -Inf, store = FALSE)
  expect_setequal(
    full$latent_parent_nodes$node_id,
    c("LATENT:F0", "LATENT:F2")
  )
  expect_identical(full$assignment, bounded$assignment)

  target <- "T_F2_2"
  top <- full$assignment$top1_family[full$assignment$individual_id == target]
  expect_identical(top, "LATENT:F2")
  old_alternative <- max(c(
    full$paternal_half_sib_loglik_matrix[target, sim$registered_ids],
    full$maternal_half_sib_loglik_matrix[target, sim$registered_ids]
  ), na.rm = TRUE)
  old_gap <- full$predictive_loglik_matrix[target, top] - old_alternative
  new_gap <- full$assignment$relation_gap_log_bf[
    full$assignment$individual_id == target
  ]
  expect_lt(new_gap, old_gap)
  threshold <- (old_gap + new_gap) / 2

  full_rejected <- .latent_two_relation_assign(sim, threshold, store = TRUE)
  bounded_rejected <- .latent_two_relation_assign(sim, threshold, store = FALSE)
  expect_identical(full_rejected$assignment, bounded_rejected$assignment)
  row <- full_rejected$assignment[
    full_rejected$assignment$individual_id == target,
    ,
    drop = FALSE
  ]
  expect_identical(row$status, "REJECT")
  expect_identical(row$reject_reason, "half_sib_like;")
  expect_identical(row$top_alternative_family, "LATENT:F2")
  expect_gt(old_gap, threshold)
  expect_lt(row$relation_gap_log_bf, threshold)

  for (field in c(
    "relation_gap_matrix",
    "relationship_alternative_loglik",
    "top_alternative_relationship",
    "top_alternative_family"
  )) {
    retained <- colnames(bounded[[field]])
    expect_equal(full[[field]][, retained, drop = FALSE], bounded[[field]])
  }
})

test_that("latent construction drops a known parent without genetic evidence", {
  genotype <- rbind(D0 = rep(NA_real_, 2L), A1 = c(0, 1), A2 = c(0, 1))
  colnames(genotype) <- c("M1", "M2")
  catalog <- .build_candidate_parents(
    role_table = data.frame(parent_id = "D0", role = "DAM"),
    genotype = genotype
  )
  nodes <- data.frame(
    node_id = "LATENT:F0",
    family_id = "F0",
    known_role = "dam",
    known_parent_id = "D0",
    corrected_log_bf = 2,
    conflict_rate = 0,
    n_examined = 2L,
    n_ref_sibs = 2L,
    stringsAsFactors = FALSE
  )
  scoring_ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F0",
    weight = 1,
    stringsAsFactors = FALSE
  )

  built <- .latent_family_input(
    nodes = nodes,
    genotype = genotype,
    candidate_parents = catalog,
    scoring_ref_sibs = scoring_ref_sibs
  )
  expect_identical(nrow(built$nodes), 0L)
  expect_length(built$parents, 0L)
  expect_null(built$ref_sibs)
})

test_that("X and L reference rows share one scaffold and differ only by role", {
  reference_family_table <- data.frame(
    family_id = c("F2", "F1"),
    status = c("ASSIGNED", "ASSIGNED"),
    assignment_ready = c(TRUE, TRUE),
    parent_status = c("BOTH_TYPED", "BOTH_TYPED"),
    n_usable_parents = c(2L, 2L),
    n_confirmed_ref_sibs = c(4L, 3L),
    n_flagged_ref_sibs = c(1L, 0L),
    equivalence_id = c("E2", "E1"),
    equivalence_set = c("E2", "E1"),
    family_identifiable = c(TRUE, TRUE),
    validation_source = c("frozen", "frozen"),
    reference_assignment_ready = c(TRUE, TRUE),
    joint_seed_eligible = c(TRUE, TRUE),
    joint_seed_source = c("frozen_reference", "frozen_reference"),
    joint_support_n = c(5L, 5L),
    joint_support_weight = c(1.5, 1.5),
    joint_activated = c(TRUE, TRUE),
    joint_status = c("RUN", "RUN"),
    label_status = c("REGISTERED", "REGISTERED"),
    extra_logical = c(TRUE, FALSE),
    extra_integer = c(7L, 8L),
    extra_numeric = c(2.5, 3.5),
    extra_character = c("a", "b"),
    stringsAsFactors = FALSE
  )
  candidates <- data.frame(
    proposed_family_id = c("X_B", "X_A"),
    candidate_reference_class = c("CLASS_B", "CLASS_A"),
    stringsAsFactors = FALSE
  )
  nodes <- data.frame(
    node_id = c("LATENT:F1", "LATENT:F2", "LATENT:F9"),
    family_id = c("F1", "F2", "F9"),
    n_ref_sibs = c(3L, 4L, 2L),
    stringsAsFactors = FALSE
  )
  x_rows <- .cross_reference_rows(reference_family_table, candidates)
  l_rows <- .latent_reference_rows(reference_family_table, nodes)

  expect_identical(names(x_rows), names(reference_family_table))
  expect_identical(names(l_rows), names(reference_family_table))
  expect_identical(
    vapply(x_rows, typeof, character(1)),
    vapply(reference_family_table, typeof, character(1))
  )
  expect_identical(
    vapply(l_rows, typeof, character(1)),
    vapply(reference_family_table, typeof, character(1))
  )
  expect_identical(rownames(x_rows), as.character(seq_len(nrow(candidates))))
  expect_identical(rownames(l_rows), as.character(seq_len(nrow(nodes))))

  for (rows in list(x_rows, l_rows)) {
    expect_identical(rows$assignment_ready, rep(FALSE, nrow(rows)))
    expect_identical(rows$n_flagged_ref_sibs, rep(0L, nrow(rows)))
    expect_identical(rows$family_identifiable, rep(TRUE, nrow(rows)))
    expect_identical(rows$reference_assignment_ready, rep(FALSE, nrow(rows)))
    expect_identical(rows$joint_seed_eligible, rep(FALSE, nrow(rows)))
    expect_identical(rows$joint_seed_source, rep("none", nrow(rows)))
    expect_identical(rows$joint_support_n, rep(0L, nrow(rows)))
    expect_identical(rows$joint_support_weight, rep(0, nrow(rows)))
    expect_identical(rows$joint_activated, rep(FALSE, nrow(rows)))
    expect_identical(rows$joint_status, rep("NOT_RUN", nrow(rows)))
    expect_identical(rows$extra_logical, rep(FALSE, nrow(rows)))
    expect_identical(rows$extra_integer, rep(0L, nrow(rows)))
    expect_identical(rows$extra_numeric, rep(NA_real_, nrow(rows)))
    expect_identical(rows$extra_character, rep(NA_character_, nrow(rows)))
  }

  expect_identical(x_rows$family_id, candidates$proposed_family_id)
  expect_identical(
    x_rows$status,
    rep("UNREGISTERED_CROSS", nrow(candidates))
  )
  expect_identical(x_rows$parent_status, candidates$candidate_reference_class)
  expect_identical(x_rows$n_usable_parents, rep(2L, nrow(candidates)))
  expect_identical(x_rows$n_confirmed_ref_sibs, rep(0L, nrow(candidates)))
  expect_identical(x_rows$equivalence_id, candidates$proposed_family_id)
  expect_identical(x_rows$equivalence_set, candidates$proposed_family_id)
  expect_identical(
    x_rows$validation_source,
    rep("cross_discovery", nrow(candidates))
  )
  expect_identical(x_rows$label_status, rep(NA_character_, nrow(candidates)))

  expect_identical(l_rows$family_id, nodes$node_id)
  expect_identical(l_rows$status, rep("LATENT_PARENT_NODE", nrow(nodes)))
  expect_identical(
    l_rows$parent_status,
    rep("PROVISIONAL_PARENT_PAIR", nrow(nodes))
  )
  expect_identical(l_rows$n_usable_parents, rep(1L, nrow(nodes)))
  expect_identical(l_rows$n_confirmed_ref_sibs, nodes$n_ref_sibs)
  expect_identical(l_rows$equivalence_id, c("E1", "E2", "LATENT:F9"))
  expect_identical(l_rows$equivalence_set, c("E1", "E2", "LATENT:F9"))
  expect_identical(
    l_rows$validation_source,
    rep("latent_parent_node", nrow(nodes))
  )
  expect_identical(l_rows$label_status, rep("REGISTERED_ONLY", nrow(nodes)))
})

test_that("X and L reference rows fill only the optional fields present", {
  core <- data.frame(
    family_id = "F1",
    status = "ASSIGNED",
    assignment_ready = TRUE,
    parent_status = "BOTH_TYPED",
    n_usable_parents = 2L,
    n_confirmed_ref_sibs = 3L,
    n_flagged_ref_sibs = 0L,
    equivalence_id = "E1",
    equivalence_set = "E1",
    family_identifiable = TRUE,
    validation_source = "frozen",
    stringsAsFactors = FALSE
  )
  candidates <- data.frame(
    proposed_family_id = "X1",
    candidate_reference_class = "CLASS",
    stringsAsFactors = FALSE
  )
  nodes <- data.frame(
    node_id = "LATENT:F1",
    family_id = "F1",
    n_ref_sibs = 3L,
    stringsAsFactors = FALSE
  )
  x_rows <- .cross_reference_rows(core, candidates)
  l_rows <- .latent_reference_rows(core, nodes)

  optional <- c(
    "reference_assignment_ready", "joint_seed_eligible", "joint_seed_source",
    "joint_support_n", "joint_support_weight", "joint_activated",
    "joint_status", "label_status"
  )
  expect_false(any(optional %in% names(x_rows)))
  expect_false(any(optional %in% names(l_rows)))
  expect_identical(x_rows$family_id, "X1")
  expect_identical(l_rows$family_id, "LATENT:F1")
})

test_that("X and L reference rows keep their zero-input contract", {
  core <- data.frame(
    family_id = "F1",
    status = "ASSIGNED",
    assignment_ready = TRUE,
    parent_status = "BOTH_TYPED",
    n_usable_parents = 2L,
    n_confirmed_ref_sibs = 3L,
    n_flagged_ref_sibs = 0L,
    equivalence_id = "E1",
    equivalence_set = "E1",
    family_identifiable = TRUE,
    validation_source = "frozen",
    stringsAsFactors = FALSE
  )
  candidates <- data.frame(
    proposed_family_id = "X1",
    candidate_reference_class = "CLASS",
    stringsAsFactors = FALSE
  )
  nodes <- data.frame(
    node_id = "LATENT:F1",
    family_id = "F1",
    n_ref_sibs = 3L,
    stringsAsFactors = FALSE
  )

  # Empty candidate/node sets are rejected by the scalar role fields; both
  # callers return before reaching these helpers when their input is empty.
  expect_error(
    .cross_reference_rows(core, candidates[0, , drop = FALSE]),
    "replacement has 1 row, data has 0"
  )
  expect_error(
    .latent_reference_rows(core, nodes[0, , drop = FALSE]),
    "replacement has 1 row, data has 0"
  )

  empty <- core[0, , drop = FALSE]
  x_rows <- .cross_reference_rows(empty, candidates)
  l_rows <- .latent_reference_rows(empty, nodes)
  expect_identical(x_rows$family_id, "X1")
  expect_identical(x_rows$status, "UNREGISTERED_CROSS")
  expect_identical(x_rows$assignment_ready, FALSE)
  expect_identical(l_rows$family_id, "LATENT:F1")
  expect_identical(l_rows$status, "LATENT_PARENT_NODE")
  expect_identical(l_rows$assignment_ready, FALSE)
  expect_identical(l_rows$equivalence_id, "LATENT:F1")
  expect_identical(l_rows$n_confirmed_ref_sibs, 3L)
})
