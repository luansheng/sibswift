# test-topology-relation-gate.R — Topology-aware relationship gate (design §4.6)

.topology_shared_dam_scenario <- function(n_drop = 5L) {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 100,
    n_offspring_per_family = 6,
    n_ref_sibs_per_family = 6,
    n_unknown = 0,
    n_shared_dam_families = 1,
    seed = 2
  ))
  parents <- sim$parents
  parents$sire_id <- NA_character_
  ref_sibs <- sim$ref_sibs
  drop <- tail(ref_sibs$individual_id[ref_sibs$family_id == "FAM002"], n_drop)
  ref_sibs <- ref_sibs[
    !(ref_sibs$family_id == "FAM002" & ref_sibs$individual_id %in% drop),
    ,
    drop = FALSE
  ]
  list(
    genotype = sim$genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = grep("FAM002_OFF", rownames(sim$genotype), value = TRUE)
  )
}

.topology_half_sib_scenario <- function() {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 4,
    n_snps = 300,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 3,
    n_unknown = 4,
    n_unknown_families = 1,
    n_shared_sire_families = 1,
    seed = 21
  ))
  parents <- sim$parents[sim$parents$family_id != "FAM002", , drop = FALSE]
  ref_sibs <- sim$ref_sibs[sim$ref_sibs$family_id != "FAM002", , drop = FALSE]
  test_ids <- c(
    grep("FAM002_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE),
    grep("FAM001_OFF", rownames(sim$genotype), value = TRUE)
  )
  list(
    genotype = sim$genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids
  )
}

test_that("shared-dam half-sib alternative is exempted only when dam reuse is allowed", {
  scenario <- .topology_shared_dam_scenario()
  strong_scenario <- .topology_shared_dam_scenario(n_drop = 3L)
  target <- "FAM002_OFF6"
  run <- function(mating_system, input = scenario) {
    suppressMessages(sibswift_assign(
      genotype = input$genotype,
      parents = input$parents,
      ref_sibs = input$ref_sibs,
      test_ids = input$test_ids,
      reference_policy = "none",
      mating_system = mating_system,
      backend = "R"
    ))
  }
  default_result <- run(NULL)
  reuse_result <- run(list(allow_dam_reuse = TRUE), strong_scenario)

  default_row <- default_result$assignment[
    default_result$assignment$individual_id == target,
    ,
    drop = FALSE
  ]
  expect_identical(default_row$top1_family, "FAM002")
  expect_identical(default_row$status, "REJECT")
  expect_match(default_row$reject_reason, "half_sib_like;", fixed = TRUE)
  expect_identical(default_row$top_alternative_relationship, "MHS")
  expect_identical(default_row$top_alternative_family, "FAM001")
  expect_true(is.na(default_row$shared_parent_annotation))

  reuse_row <- reuse_result$assignment[
    reuse_result$assignment$individual_id == target,
    ,
    drop = FALSE
  ]
  expect_identical(reuse_row$status, "ASSIGNED")
  expect_identical(reuse_row$assigned_family, "FAM002")
  expect_identical(reuse_row$assigned_node_type, "registered_cross")
  shared_dam <- scenario$parents$dam_id[scenario$parents$family_id == "FAM001"]
  expect_identical(
    reuse_row$shared_parent_annotation,
    paste0("MHS@FAM001:shared_dam=", shared_dam)
  )
  expect_gte(reuse_row$relation_gap_log_bf, log(10))
  expect_gte(reuse_row$resolution_gap_log_bf, log(10))

  weak_result <- run(list(allow_dam_reuse = TRUE))
  weak_row <- weak_result$assignment[
    weak_result$assignment$individual_id == target,
    ,
    drop = FALSE
  ]
  expect_identical(weak_row$status, "REJECT")
  expect_match(
    weak_row$reject_reason,
    "shared_parent_unresolved;",
    fixed = TRUE
  )
  expect_match(
    weak_row$shared_parent_annotation,
    paste0("shared_parent_unresolved:shared_dam=", shared_dam),
    fixed = TRUE
  )
})

test_that("sire reuse exemption keeps unregistered half-sib pollution rejected", {
  scenario <- .topology_half_sib_scenario()
  result <- suppressMessages(sibswift_assign(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    reference_policy = "none",
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE),
    backend = "R"
  ))
  assignment <- result$assignment[
    match(scenario$test_ids, result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  pollution <- grepl("FAM002_OFF", assignment$individual_id)
  unknown <- grepl("^UNKNOWN", assignment$individual_id)
  known <- grepl("FAM001_OFF", assignment$individual_id)

  expect_true(all(assignment$status[pollution] == "REJECT"))
  expect_true(all(grepl(
    "half_sib_like",
    assignment$reject_reason[pollution]
  )))
  expect_true(all(is.na(assignment$shared_parent_annotation[pollution])))
  expect_true(all(assignment$status[unknown] == "REJECT"))
  expect_true(all(grepl(
    "relationship_unknown_like",
    assignment$reject_reason[unknown]
  )))
  expect_true(all(assignment$status[known] == "ASSIGNED"))
  expect_identical(assignment$assigned_family[known], rep("FAM001", sum(known)))
})

test_that("single-parent family with reference siblings is assignable and marked as degenerate-exempt", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 100,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    seed = 3
  ))
  parents <- sim$parents
  parents$sire_id <- NA_character_
  test_ids <- grep("FAM002_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(sibswift_assign(
    genotype = sim$genotype,
    parents = parents,
    ref_sibs = sim$ref_sibs,
    test_ids = test_ids,
    reference_policy = "none",
    backend = "R"
  ))
  assignment <- result$assignment[
    match(test_ids, result$assignment$individual_id),
    ,
    drop = FALSE
  ]

  expect_gte(mean(assignment$status == "ASSIGNED"), 0.8)
  expect_true(all(
    assignment$assigned_family[assignment$status == "ASSIGNED"] == "FAM002"
  ))
  expect_true(all(
    assignment$relation_gate_scope == "SINGLE_PARENT_DEGENERATE_EXEMPT"
  ))
  expect_true(all(assignment$assigned_node_type == "registered_cross"))

  legacy <- .relationship_alternative(
    result$predictive_loglik_matrix,
    result$paternal_half_sib_loglik_matrix,
    result$maternal_half_sib_loglik_matrix,
    result$background_loglik
  )
  topology_gap <- result$relation_gap_matrix[, "FAM002"]
  expect_true(all(topology_gap >= legacy$relation_gap[, "FAM002"]))
})

test_that("single-parent record without offspring evidence is never bound", {
  genotype <- matrix(
    c(0, 1, 2, 0, 0, 1, 1, 0),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(c("S1", "T1"), paste0("M", 1:4))
  )
  parents <- data.frame(
    family_id = "F1",
    sire_id = "S1",
    dam_id = NA_character_
  )
  result <- suppressMessages(sibswift_assign(genotype = genotype, parents = parents, test_ids = "T1",
                               population_af = rep(0.5, 4), error_rate = 0.01, reference_policy = "none",
                               backend = "R", control = list(tau_known_bf = -Inf, tau_gap_bf = -Inf,
                                 tau_relation_bf = -Inf, min_effective_markers = 0, max_conflict = 1)))

  # Design 4.6 (2026-10-08): the self half-sib of a single-parent record is the
  # same model by construction, so it leaves the alternative set and the gate
  # no longer ties. The exemption is topological only: with no offspring
  # evidence of its own the record still may not carry a family_id, so the
  # refusal moves from the relation gate to the reference tier.
  expect_gt(result$relation_gap_matrix["T1", "F1"], 0)
  expect_identical(result$assignment$status, "REJECT")
  expect_identical(result$assignment$assigned_family, "REJECT")
  expect_false(grepl(
    "insufficient_relationship_information",
    result$assignment$reject_reason,
    fixed = TRUE
  ))
  # The only registered family is this one, so no family in the reference can
  # carry a label at all and the reference-level reason names that condition.
  expect_false(result$params$eligible_family_count > 0L)
  expect_match(result$assignment$reject_reason, "no_eligible_reference")
  expect_identical(
    result$assignment$relation_gate_scope,
    "SINGLE_PARENT_DEGENERATE_EXEMPT"
  )
  expect_true(is.na(result$assignment$shared_parent_annotation))
  expect_identical(result$assignment$assigned_node_type, "registered_cross")

  # Scored but not bound: the tier restricts the label, not the scoring.
  expect_true("F1" %in% colnames(result$score_matrix))
  expect_identical(colnames(result$score_matrix), "F1")
  expect_false(result$reference_family_table$assignment_ready)
  expect_identical(
    result$reference_family_table$qualification_tier,
    "PARENT_OFFSPRING_EVIDENCE"
  )
})

test_that("single-parent exemption removes only the degenerate self alternative", {
  family_ids <- c("F1", "F2")
  mode_table <- data.frame(
    family_id = family_ids,
    has_sire = c(FALSE, TRUE),
    has_dam = c(TRUE, TRUE),
    n_known_parents = c(1L, 2L),
    n_ref_sibs = c(2L, 2L),
    mode = c("duo_ref_sib", "trio_ref_sib"),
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
      dam_id = "D2",
      sire_geno = NULL,
      dam_geno = NULL
    )
  )
  topology <- .relationship_topology(
    family_ids = family_ids,
    mode_table = mode_table,
    parent_entries = parent_entries,
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = FALSE)
  )
  expect_identical(unname(topology$gate_scope), c(
    "SINGLE_PARENT_DEGENERATE_EXEMPT",
    "STANDARD"
  ))

  full_sib <- matrix(
    c(8, 2),
    nrow = 1,
    dimnames = list("T1", family_ids)
  )
  paternal <- matrix(
    c(1, 1),
    nrow = 1,
    dimnames = dimnames(full_sib)
  )
  maternal <- matrix(
    c(8, 7.5),
    nrow = 1,
    dimnames = dimnames(full_sib)
  )
  alternative <- .topology_alternative(
    full_sib_loglik = full_sib,
    paternal_half_sib_loglik = paternal,
    maternal_half_sib_loglik = maternal,
    unknown_loglik = c(T1 = 0),
    topology = topology
  )
  expect_identical(
    unname(alternative$alternative_loglik[, "F1"]),
    7.5
  )
  expect_identical(unname(alternative$relationship[, "F1"]), "MHS")
  expect_identical(unname(alternative$family_id[, "F1"]), "F2")
  expect_identical(unname(alternative$relation_gap[, "F1"]), 0.5)
  expect_true(is.na(alternative$shared_parent_annotation[, "F1"]))

  legacy <- .relationship_alternative(
    full_sib,
    paternal,
    maternal,
    unknown_loglik = c(T1 = 0)
  )
  expect_identical(unname(legacy$alternative_loglik), 8)
  expect_identical(unname(legacy$relation_gap[, "F1"]), 0)

  sire_only_table <- mode_table
  sire_only_table$has_sire <- c(TRUE, TRUE)
  sire_only_table$has_dam <- c(FALSE, TRUE)
  sire_only_topology <- .relationship_topology(
    family_ids = family_ids,
    mode_table = sire_only_table,
    parent_entries = list(
      F1 = list(
        family_id = "F1",
        sire_id = "S1",
        dam_id = NA_character_,
        sire_geno = NULL,
        dam_geno = NULL
      ),
      F2 = parent_entries$F2
    ),
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = FALSE)
  )
  sire_side <- .topology_alternative(
    full_sib_loglik = full_sib,
    paternal_half_sib_loglik = matrix(
      c(8, 1),
      nrow = 1,
      dimnames = dimnames(full_sib)
    ),
    maternal_half_sib_loglik = paternal,
    unknown_loglik = c(T1 = 0),
    topology = sire_only_topology
  )
  expect_identical(unname(sire_side$alternative_loglik[, "F1"]), 1)
  expect_identical(unname(sire_side$relation_gap[, "F1"]), 7)
})

test_that("topology-aware gate matches the legacy global max under default flags", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 120,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    seed = 31
  ))
  test_ids <- c(
    grep("_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  )
  run <- function(mating_system) {
    suppressMessages(sibswift_assign(
      genotype = sim$genotype,
      parents = sim$parents,
      ref_sibs = sim$ref_sibs,
      test_ids = test_ids,
      reference_policy = "none",
      mating_system = mating_system,
      backend = "R"
    ))
  }
  default_result <- run(NULL)
  explicit_result <- run(list(allow_sire_reuse = FALSE, allow_dam_reuse = FALSE))
  partial_result <- run(list(allow_sire_reuse = FALSE))

  expect_identical(default_result$assignment, explicit_result$assignment)
  expect_identical(default_result$assignment, partial_result$assignment)
  expect_identical(
    default_result$relation_gap_matrix,
    explicit_result$relation_gap_matrix
  )

  legacy <- .relationship_alternative(
    default_result$predictive_loglik_matrix,
    default_result$paternal_half_sib_loglik_matrix,
    default_result$maternal_half_sib_loglik_matrix,
    default_result$background_loglik
  )
  expect_equal(default_result$relation_gap_matrix, legacy$relation_gap)
  expect_identical(
    unname(default_result$relationship_alternative_loglik),
    matrix(
      rep(
        legacy$alternative_loglik[rownames(default_result$relation_gap_matrix)],
        times = ncol(default_result$relation_gap_matrix)
      ),
      nrow = nrow(default_result$relation_gap_matrix)
    )
  )

  shared <- .topology_shared_dam_scenario()
  shared_default <- suppressMessages(sibswift_assign(
    genotype = shared$genotype,
    parents = shared$parents,
    ref_sibs = shared$ref_sibs,
    test_ids = shared$test_ids,
    reference_policy = "none",
    backend = "R"
  ))
  shared_explicit <- suppressMessages(sibswift_assign(
    genotype = shared$genotype,
    parents = shared$parents,
    ref_sibs = shared$ref_sibs,
    test_ids = shared$test_ids,
    reference_policy = "none",
    mating_system = list(allow_sire_reuse = FALSE, allow_dam_reuse = FALSE),
    backend = "R"
  ))
  expect_identical(shared_default$assignment, shared_explicit$assignment)
  expect_identical(
    shared_default$relation_gap_matrix,
    shared_explicit$relation_gap_matrix
  )
})
