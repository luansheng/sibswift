# test-topology-relation-gate.R — Topology-aware relationship gate (design §4.6)

.topology_shared_dam_scenario <- function(n_drop = 5L) {
  sim <- suppressMessages(simulate_sibship_data(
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
  sim <- suppressMessages(simulate_sibship_data(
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
    suppressMessages(assign_families(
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
  result <- suppressMessages(assign_families(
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
  sim <- suppressMessages(simulate_sibship_data(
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
  result <- suppressMessages(assign_families(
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
  result <- suppressMessages(assign_families(genotype = genotype, parents = parents, test_ids = "T1",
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
  sim <- suppressMessages(simulate_sibship_data(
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
    suppressMessages(assign_families(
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
  shared_default <- suppressMessages(assign_families(
    genotype = shared$genotype,
    parents = shared$parents,
    ref_sibs = shared$ref_sibs,
    test_ids = shared$test_ids,
    reference_policy = "none",
    backend = "R"
  ))
  shared_explicit <- suppressMessages(assign_families(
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

test_that("single-parent predictive likelihood matches closed-form sibling mate update", {
  genotype <- matrix(
    c(0L, 1L, 1L, 2L, 0L, 1L, 2L, NA_integer_),
    ncol = 1L,
    dimnames = list(
      c("S_HOM", "S_HET", "R_HET", "R_ALT", "T0", "T1", "T2", "R_NA"),
      "M1"
    )
  )
  parents <- data.frame(
    family_id = c("F_HOM", "F_HET"),
    sire_id = c("S_HOM", "S_HET"),
    dam_id = c(NA_character_, NA_character_),
    stringsAsFactors = FALSE
  )
  test_ids <- c("T0", "T1", "T2")
  loose_ctrl <- list(
    tau_known_bf = -Inf,
    tau_gap_bf = -Inf,
    tau_relation_bf = -Inf,
    min_effective_markers = 0,
    max_conflict = 1,
    ref_sib_contamination = 0
  )

  # k = 0 effective reference siblings (missing table, zero weight, or all-NA):
  # full-sib and same-side half-sib predictive distributions are identical.
  res_0o <- suppressMessages(assign_families(
    genotype = genotype,
    parents = parents["1", , drop = FALSE],
    ref_sibs = NULL,
    test_ids = test_ids,
    population_af = 0.25,
    error_rate = 0,
    reference_policy = "none",
    control = loose_ctrl
  ))
  expect_equal(
    unname(exp(res_0o$predictive_loglik_matrix[, "F_HOM"])),
    c(0.75, 0.25, 0),
    tolerance = 1e-14
  )
  expect_equal(
    res_0o$predictive_loglik_matrix[, "F_HOM"],
    res_0o$paternal_half_sib_loglik_matrix[, "F_HOM"],
    tolerance = 1e-15
  )

  # Include a second family with weight = 1 so table-level weight validation
  # passes while F_HOM itself has zero effective reference-sibling weight.
  zero_wt_sibs <- data.frame(
    individual_id = c("R_HET", "R_ALT"),
    family_id = c("F_HOM", "F_HET"),
    weight = c(0, 1),
    stringsAsFactors = FALSE
  )
  na_sibs <- data.frame(
    individual_id = c("R_NA", "R_ALT"),
    family_id = c("F_HOM", "F_HET"),
    weight = c(1, 1),
    stringsAsFactors = FALSE
  )
  for (empty_sibs in list(zero_wt_sibs, na_sibs)) {
    mode_tbl <- classify_assignment_mode(
      genotype = genotype,
      parents = parents,
      ref_sibs = empty_sibs
    )
    f_hom_mode <- mode_tbl[mode_tbl$family_id == "F_HOM", , drop = FALSE]
    expect_identical(f_hom_mode$n_ref_sibs, 0L)
    expect_identical(f_hom_mode$mode, "duo_no_ref_sib")

    res_empty <- suppressMessages(assign_families(
      genotype = genotype,
      parents = parents,
      ref_sibs = empty_sibs,
      test_ids = test_ids,
      population_af = 0.25,
      error_rate = 0,
      reference_policy = "none",
      control = loose_ctrl
    ))
    expect_equal(
      res_empty$predictive_loglik_matrix[, "F_HOM"],
      res_empty$paternal_half_sib_loglik_matrix[, "F_HOM"],
      tolerance = 1e-15
    )
  }

  # k = 1 effective sibling (S_HOM = 0, R_HET = 1 at p = 0.25, error_rate = 0):
  # P_FS(T = 0, 1, 2) = (3/8, 5/8, 0) != P_PHS(T = 0, 1, 2) = (3/4, 1/4, 0).
  sibs_1o <- data.frame(
    individual_id = c("R_HET", "R_ALT"),
    family_id = c("F_HOM", "F_HET"),
    stringsAsFactors = FALSE
  )
  res_p25 <- suppressMessages(assign_families(
    genotype = genotype,
    parents = parents,
    ref_sibs = sibs_1o,
    test_ids = test_ids,
    population_af = 0.25,
    error_rate = 0,
    reference_policy = "none",
    control = loose_ctrl
  ))
  expect_equal(
    unname(exp(res_p25$predictive_loglik_matrix[, "F_HOM"])),
    c(0.375, 0.625, 0),
    tolerance = 1e-14
  )
  expect_equal(
    unname(exp(res_p25$paternal_half_sib_loglik_matrix[, "F_HOM"])),
    c(0.75, 0.25, 0),
    tolerance = 1e-14
  )

  # Under error_rate = 0 and ref_sib_contamination = 0:
  # - Heterozygous parent (S_HET = 1) with homozygous sibling R_ALT = 2 at p = 0.5
  #   updates the mate posterior so P_FS = (1/8, 1/2, 3/8) != P_PHS = (1/4, 1/2, 1/4);
  # - Heterozygous parent (S_HET = 1) with heterozygous sibling R_HET = 1 leaves
  #   the mate posterior at HWE for any p, so P_FS == P_PHS;
  # - Homozygous parent (S_HOM = 0) with R_HET = 1 at p = 0.5 gives P_FS(T1) = 0.75 != 0.50.
  res_p50 <- suppressMessages(assign_families(
    genotype = genotype,
    parents = parents,
    ref_sibs = sibs_1o,
    test_ids = test_ids,
    population_af = 0.5,
    error_rate = 0,
    reference_policy = "none",
    control = loose_ctrl
  ))
  expect_equal(
    unname(exp(res_p50$predictive_loglik_matrix[, "F_HET"])),
    c(0.125, 0.5, 0.375),
    tolerance = 1e-14
  )
  expect_equal(
    unname(exp(res_p50$paternal_half_sib_loglik_matrix[, "F_HET"])),
    c(0.25, 0.5, 0.25),
    tolerance = 1e-14
  )
  expect_equal(
    unname(exp(res_p50$predictive_loglik_matrix["T1", "F_HOM"])),
    0.75,
    tolerance = 1e-14
  )
  expect_equal(
    unname(exp(res_p50$paternal_half_sib_loglik_matrix["T1", "F_HOM"])),
    0.5,
    tolerance = 1e-14
  )

  sibs_het_het <- data.frame(
    individual_id = c("R_HET", "R_HET"),
    family_id = c("F_HOM", "F_HET"),
    stringsAsFactors = FALSE
  )
  res_het_invariant <- suppressMessages(assign_families(
    genotype = genotype,
    parents = parents["2", , drop = FALSE],
    ref_sibs = sibs_het_het["2", , drop = FALSE],
    test_ids = test_ids,
    population_af = 0.25,
    error_rate = 0,
    reference_policy = "none",
    control = loose_ctrl
  ))
  expect_equal(
    res_het_invariant$predictive_loglik_matrix[, "F_HET"],
    res_het_invariant$paternal_half_sib_loglik_matrix[, "F_HET"],
    tolerance = 1e-15
  )

  # Two observations identify a heterozygous mate. At p = 0.5 the
  # transmission probability returns to the population frequency.
  balanced <- data.frame(individual_id = c("R_HET", "R_ZERO"), family_id = "F_HOM")
  for (backend in c("cpp", "R")) {
    for (role in c("sire", "dam")) {
      typed <- parents[1L, , drop = FALSE]
      if (role == "dam") {
        typed$dam_id <- typed$sire_id
        typed$sire_id <- NA_character_
      }
      fit <- suppressMessages(assign_families(
        genotype = rbind(genotype, R_ZERO = 0L),
        parents = typed, ref_sibs = balanced, test_ids = test_ids,
        population_af = 0.5, error_rate = 0, reference_policy = "none",
        backend = backend, control = loose_ctrl
      ))
      half <- if (role == "sire") {
        fit$paternal_half_sib_loglik_matrix
      } else {
        fit$maternal_half_sib_loglik_matrix
      }
      expect_equal(unname(exp(fit$predictive_loglik_matrix[, 1L])), c(0.5, 0.5, 0))
      expect_equal(fit$predictive_loglik_matrix, half, tolerance = 1e-14)
    }
  }

  # Sire/dam symmetry: swapping the known parent from sire to dam preserves
  # full-sib and known-parent half-sib predictive likelihoods bit for bit.
  dam_parents <- data.frame(
    family_id = c("F_HOM", "F_HET"),
    sire_id = c(NA_character_, NA_character_),
    dam_id = c("S_HOM", "S_HET"),
    stringsAsFactors = FALSE
  )
  res_dam <- suppressMessages(assign_families(
    genotype = genotype,
    parents = dam_parents,
    ref_sibs = sibs_1o,
    test_ids = test_ids,
    population_af = 0.25,
    error_rate = 0,
    reference_policy = "none",
    control = loose_ctrl
  ))
  expect_identical(
    res_dam$predictive_loglik_matrix,
    res_p25$predictive_loglik_matrix
  )
  expect_identical(
    res_dam$maternal_half_sib_loglik_matrix,
    res_p25$paternal_half_sib_loglik_matrix
  )
})

test_that("zero-effective-sibling single-parent families never bind across policies", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 250,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    error_rate = 0.005,
    seed = 1721
  ))
  geno <- sim$genotype
  geno <- rbind(geno, REF_ALL_NA = rep(NA_integer_, ncol(geno)))

  # FAM001 is a complete 2P+2O family so eligible_family_count >= 1L;
  # FAM002 is a single-parent family whose reference siblings have zero
  # effective information (absent, zero-weight, all-NA, or check-rejected).
  base_parents <- sim$parents[sim$parents$family_id %in% c("FAM001", "FAM002"), , drop = FALSE]
  sire_only_parents <- base_parents
  sire_only_parents$dam_id[sire_only_parents$family_id == "FAM002"] <- NA_character_
  dam_only_parents <- base_parents
  dam_only_parents$sire_id[dam_only_parents$family_id == "FAM002"] <- NA_character_

  fam1_sibs <- sim$ref_sibs[sim$ref_sibs$family_id == "FAM001", , drop = FALSE]
  fam2_sibs <- sim$ref_sibs[sim$ref_sibs$family_id == "FAM002", , drop = FALSE]
  misassigned_sib <- fam1_sibs[1L, , drop = FALSE]
  misassigned_sib$individual_id <- "FAM001_OFF2"
  misassigned_sib$family_id <- "FAM002"

  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c(sim$parents$sire_id[3L], sim$parents$dam_id[3L]),
      role = c("SIRE", "DAM")
    ),
    genotype = geno
  )
  expect_true(.use_bounded_layout(FALSE, candidates))
  expect_false(.use_bounded_layout(TRUE, candidates))

  target_id <- "FAM002_OFF1"
  check_nonbindable <- function(res, expect_full_matrix = TRUE) {
    fam2_meta <- res$reference_family_table[
      res$reference_family_table$family_id == "FAM002",
      ,
      drop = FALSE
    ]
    expect_false(fam2_meta$assignment_ready)
    expect_identical(fam2_meta$qualification_tier, "PARENT_OFFSPRING_EVIDENCE")
    if (expect_full_matrix) {
      expect_true("FAM002" %in% colnames(res$score_matrix))
    }

    row <- res$assignment[res$assignment$individual_id == target_id, , drop = FALSE]
    expect_identical(row$top1_family, "FAM002")
    expect_identical(row$status, "REJECT")
    expect_identical(row$assigned_family, "REJECT")
    expect_match(
      row$reject_reason,
      "single_parent_without_offspring_evidence;",
      fixed = TRUE
    )
  }

  zero_weight_sibs <- rbind(
    transform(fam1_sibs, weight = 1),
    transform(fam2_sibs, weight = 0)
  )
  all_na_row <- fam1_sibs[1L, , drop = FALSE]
  all_na_row$individual_id <- "REF_ALL_NA"
  all_na_row$family_id <- "FAM002"
  all_na_sibs <- rbind(fam1_sibs, all_na_row)

  # Row-subsetted sibswift_ref_sibs objects retain the full-cohort `geno`
  # attribute (as in L-node slices); effective-sibling counting must align by
  # `individual_id` rather than recycling row counts.
  prep_sibs <- .prepare_ref_sibs(rbind(fam1_sibs, fam2_sibs), geno)
  sub_sibs <- prep_sibs[prep_sibs$family_id == "FAM002", , drop = FALSE]
  sub_mode <- classify_assignment_mode(
    geno,
    sire_only_parents[sire_only_parents$family_id == "FAM002", , drop = FALSE],
    sub_sibs
  )
  expect_identical(sub_mode$mode, "duo_ref_sib")
  expect_identical(sub_mode$n_ref_sibs, nrow(fam2_sibs))

  for (p_tbl in list(sire_only_parents, dam_only_parents)) {
    for (sib_tbl in list(fam1_sibs, zero_weight_sibs, all_na_sibs)) {
      res_none <- suppressMessages(assign_families(
        genotype = geno,
        parents = p_tbl,
        ref_sibs = sib_tbl,
        test_ids = c("FAM001_OFF1", target_id),
        reference_policy = "none"
      ))
      check_nonbindable(res_none)

      # Candidate parents are required to exercise the bounded implementation.
      candidate_check <- suppressMessages(check_reference_records(
        genotype = geno, parents = p_tbl, ref_sibs = sib_tbl,
        candidate_parents = candidates, allow_unverified_parents = TRUE
      ))
      score_candidates <- function(full) {
        suppressMessages(assign_families(
          genotype = geno, parents = p_tbl, ref_sibs = sib_tbl,
          candidate_parents = candidates, reference_check = candidate_check,
          test_ids = c("FAM001_OFF1", target_id),
          control = list(store_full_matrices = full)
        ))
      }
      bounded <- score_candidates(FALSE)
      full <- score_candidates(TRUE)
      check_nonbindable(bounded, expect_full_matrix = FALSE)
      check_nonbindable(full)
      for (field in c("top1_family", "status", "assigned_family", "reject_reason")) {
        expect_identical(bounded$assignment[[field]], full$assignment[[field]])
      }

      checked_empty <- suppressMessages(check_reference_records(
        genotype = geno,
        parents = p_tbl,
        ref_sibs = sib_tbl,
        allow_unverified_parents = TRUE
      ))
      checked_fam2 <- checked_empty$families[
        checked_empty$families$family_id == "FAM002",
        ,
        drop = FALSE
      ]
      expect_false(checked_fam2$assignment_ready)
      expect_identical(checked_fam2$qualification_tier, "PARENT_OFFSPRING_EVIDENCE")
      res_strict <- suppressMessages(assign_families(
        genotype = geno,
        parents = p_tbl,
        ref_sibs = sib_tbl,
        test_ids = c("FAM001_OFF1", target_id),
        reference_check = checked_empty,
        reference_policy = "strict"
      ))
      check_nonbindable(res_strict)
    }

    # Listed reference sibling exists in input, but reference checking flags it
    # as misassigned to FAM001 so frozen scoring-time siblings drop to 0 (1P+0O).
    flagged_input_sibs <- rbind(fam1_sibs, misassigned_sib)
    checked_flagged <- suppressMessages(check_reference_records(
      genotype = geno,
      parents = p_tbl,
      ref_sibs = flagged_input_sibs,
      allow_unverified_parents = TRUE
    ))
    flagged_fam2 <- checked_flagged$families[
      checked_flagged$families$family_id == "FAM002",
      ,
      drop = FALSE
    ]
    expect_false(flagged_fam2$assignment_ready)
    expect_identical(flagged_fam2$qualification_tier, "PARENT_OFFSPRING_EVIDENCE")
    res_flagged_sibs <- suppressMessages(assign_families(
      genotype = geno,
      parents = p_tbl,
      ref_sibs = flagged_input_sibs,
      test_ids = c("FAM001_OFF1", target_id),
      reference_check = checked_flagged,
      reference_policy = "strict"
    ))
    check_nonbindable(res_flagged_sibs)

    # Contrast with a valid 1P+1O family under allow_unverified_parents = TRUE:
    # its safe sibling is retained in scoring (`n_ref_sibs == 1L`, bindable).
    valid_1p1o_sibs <- rbind(fam1_sibs, fam2_sibs[1L, , drop = FALSE])
    checked_1p1o <- suppressMessages(check_reference_records(
      genotype = geno,
      parents = p_tbl,
      ref_sibs = valid_1p1o_sibs,
      allow_unverified_parents = TRUE
    ))
    expect_true(
      checked_1p1o$families$assignment_ready[
        checked_1p1o$families$family_id == "FAM002"
      ]
    )
    res_1p1o <- suppressMessages(assign_families(
      genotype = geno,
      parents = p_tbl,
      ref_sibs = valid_1p1o_sibs,
      test_ids = c("FAM001_OFF1", target_id),
      reference_check = checked_1p1o,
      reference_policy = "strict"
    ))
    expect_true(
      res_1p1o$reference_family_table$assignment_ready[
        res_1p1o$reference_family_table$family_id == "FAM002"
      ]
    )
    expect_identical(
      res_1p1o$mode_table$n_ref_sibs[res_1p1o$mode_table$family_id == "FAM002"],
      1L
    )
  }
})

test_that("single-parent resolution gate rejects half-sibs and collateral relatives with R/C++ bitwise parity", {
  withr::local_seed(1722)
  n_snps <- 200L
  af <- stats::runif(n_snps, 0.25, 0.5)
  draw_founder <- function() {
    stats::rbinom(n_snps, 1L, af) + stats::rbinom(n_snps, 1L, af)
  }
  transmit <- function(g) {
    out <- integer(length(g))
    out[g == 2L] <- 1L
    het <- which(g == 1L)
    if (length(het) > 0L) {
      out[het] <- stats::rbinom(length(het), 1L, 0.5)
    }
    out
  }
  mate_pair <- function(g1, g2, n, prefix) {
    mat <- t(replicate(n, transmit(g1) + transmit(g2)))
    rownames(mat) <- paste0(prefix, seq_len(n))
    mat
  }

  gp_sire <- draw_founder()
  gp_dam <- draw_founder()
  bro_pair <- mate_pair(gp_sire, gp_dam, 2L, "BRO_")
  sire_main <- bro_pair[1L, ]
  sire_bro <- bro_pair[2L, ]

  dam_f1 <- draw_founder()
  dam_hs <- draw_founder()
  dam_avunc <- draw_founder()
  sire_f2 <- draw_founder()
  dam_f2 <- draw_founder()

  f1_kids <- mate_pair(sire_main, dam_f1, 6L, "F1_KID_")
  f2_kids <- mate_pair(sire_f2, dam_f2, 5L, "F2_KID_")
  hs_kids <- mate_pair(sire_main, dam_hs, 4L, "HS_KID_")
  avunc_kids <- mate_pair(sire_bro, dam_avunc, 4L, "AVUNC_KID_")

  founders <- rbind(
    S1 = sire_main,
    D1 = dam_f1,
    S2 = sire_f2,
    D2 = dam_f2
  )
  genotype <- rbind(founders, f1_kids, f2_kids, hs_kids, avunc_kids)
  storage.mode(genotype) <- "integer"
  colnames(genotype) <- sprintf("M%03d", seq_len(n_snps))

  sire_parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("S1", "S2"),
    dam_id = c(NA_character_, "D2"),
    stringsAsFactors = FALSE
  )
  ref_sibs_3o <- data.frame(
    individual_id = c(paste0("F1_KID_", 1:3), paste0("F2_KID_", 1:3)),
    family_id = rep(c("F1", "F2"), each = 3L),
    stringsAsFactors = FALSE
  )
  test_ids <- c(
    paste0("F1_KID_", 4:6),
    paste0("F2_KID_", 4:5),
    rownames(hs_kids),
    rownames(avunc_kids)
  )

  # Bit-for-bit parity between H3 compiled C++ ("auto" and "full") and pure-R
  # ("r") single-parent family models, plus cross-backend agreement with
  # score_backend = "R".
  cpp_res <- suppressMessages(assign_families(
    genotype = genotype,
    parents = sire_parents,
    ref_sibs = ref_sibs_3o,
    test_ids = test_ids,
    reference_policy = "strict",
    mating_system = list(allow_sire_reuse = TRUE)
  ))
  h3_full_res <- withr::with_options(
    list(sibswift.h3_family_model = "full"),
    suppressMessages(assign_families(
      genotype = genotype,
      parents = sire_parents,
      ref_sibs = ref_sibs_3o,
      test_ids = test_ids,
      reference_policy = "strict",
      mating_system = list(allow_sire_reuse = TRUE)
    ))
  )
  h3_r_res <- withr::with_options(
    list(sibswift.h3_family_model = "r"),
    suppressMessages(assign_families(
      genotype = genotype,
      parents = sire_parents,
      ref_sibs = ref_sibs_3o,
      test_ids = test_ids,
      reference_policy = "strict",
      mating_system = list(allow_sire_reuse = TRUE)
    ))
  )
  score_r_res <- withr::with_options(
    list(sibswift.score_backend = "R", sibswift.h3_family_model = "r"),
    suppressMessages(assign_families(
      genotype = genotype,
      parents = sire_parents,
      ref_sibs = ref_sibs_3o,
      test_ids = test_ids,
      reference_policy = "strict",
      mating_system = list(allow_sire_reuse = TRUE),
      backend = "R"
    ))
  )

  for (peer in list(h3_full_res, h3_r_res)) {
    expect_identical(cpp_res$predictive_loglik_matrix, peer$predictive_loglik_matrix)
    expect_identical(
      cpp_res$paternal_half_sib_loglik_matrix,
      peer$paternal_half_sib_loglik_matrix
    )
    expect_identical(
      cpp_res$maternal_half_sib_loglik_matrix,
      peer$maternal_half_sib_loglik_matrix
    )
    expect_identical(cpp_res$relation_gap_matrix, peer$relation_gap_matrix)
    expect_identical(cpp_res$score_matrix, peer$score_matrix)
    expect_identical(
      cpp_res$assignment$resolution_gap_log_bf,
      peer$assignment$resolution_gap_log_bf
    )
    expect_identical(cpp_res$assignment$assigned_family, peer$assignment$assigned_family)
    expect_identical(cpp_res$assignment$status, peer$assignment$status)
    expect_identical(cpp_res$assignment$reject_reason, peer$assignment$reject_reason)
  }

  expect_equal(
    cpp_res$predictive_loglik_matrix,
    score_r_res$predictive_loglik_matrix,
    tolerance = 1e-12
  )
  expect_equal(
    cpp_res$assignment$resolution_gap_log_bf,
    score_r_res$assignment$resolution_gap_log_bf,
    tolerance = 1e-12
  )
  expect_identical(cpp_res$assignment$assigned_family, score_r_res$assignment$assigned_family)
  expect_identical(cpp_res$assignment$status, score_r_res$assignment$status)
  expect_identical(cpp_res$assignment$reject_reason, score_r_res$assignment$reject_reason)

  f1_rows <- cpp_res$assignment[
    cpp_res$assignment$individual_id %in% paste0("F1_KID_", 4:6),
    ,
    drop = FALSE
  ]
  expect_true(all(f1_rows$assigned_family == "F1"))
  expect_true(all(f1_rows$status == "ASSIGNED"))

  hs_rows <- cpp_res$assignment[
    cpp_res$assignment$individual_id %in% rownames(hs_kids),
    ,
    drop = FALSE
  ]
  expect_true(all(hs_rows$status == "REJECT"))
  expect_true(all(grepl("shared_parent_unresolved;", hs_rows$reject_reason, fixed = TRUE)))

  avunc_rows <- cpp_res$assignment[
    cpp_res$assignment$individual_id %in% rownames(avunc_kids),
    ,
    drop = FALSE
  ]
  expect_true(all(avunc_rows$status == "REJECT"))
  expect_true(any(grepl("shared_parent_unresolved;", avunc_rows$reject_reason, fixed = TRUE)))

  # Varying k in {1, 2, 3} and symmetric dam-only registration keep 0% HS leak.
  for (k in 1:2) {
    ref_k <- data.frame(
      individual_id = c(paste0("F1_KID_", seq_len(k)), paste0("F2_KID_", 1:3)),
      family_id = c(rep("F1", k), rep("F2", 3L)),
      stringsAsFactors = FALSE
    )
    res_k <- suppressMessages(assign_families(
      genotype = genotype,
      parents = sire_parents,
      ref_sibs = ref_k,
      test_ids = rownames(hs_kids),
      reference_policy = "none",
      mating_system = list(allow_sire_reuse = TRUE)
    ))
    expect_true(all(res_k$assignment$status == "REJECT"))
  }

  dam_parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c(NA_character_, "S2"),
    dam_id = c("S1", "D2"),
    stringsAsFactors = FALSE
  )
  dam_res <- suppressMessages(assign_families(
    genotype = genotype,
    parents = dam_parents,
    ref_sibs = ref_sibs_3o,
    test_ids = test_ids,
    reference_policy = "strict",
    mating_system = list(allow_dam_reuse = TRUE)
  ))
  expect_identical(dam_res$assignment$assigned_family, cpp_res$assignment$assigned_family)
  expect_identical(dam_res$assignment$status, cpp_res$assignment$status)
})

test_that("no shared observations leave a single-parent decision dependent on mating design", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3, n_snps = 500, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2, n_unknown = 0, error_rate = 0.005, seed = 1721
  ))
  g <- sim$genotype
  parents <- sim$parents
  parents$dam_id <- NA_character_
  refs <- sim$ref_sibs
  g[refs$individual_id[refs$family_id == "FAM002"], 101:500] <- NA_integer_
  g["FAM002_OFF1", 1:100] <- NA_integer_
  checked <- suppressMessages(check_reference_records(
    g, parents = parents, ref_sibs = refs, allow_unverified_parents = TRUE
  ))
  for (reuse in c(FALSE, TRUE)) {
    fit <- suppressMessages(assign_families(
      g, parents = parents, ref_sibs = refs, test_ids = "FAM002_OFF1",
      reference_check = checked, mating_system = list(allow_sire_reuse = reuse)
    ))
    expect_identical(fit$assignment$top1_family, "FAM002")
    expect_identical(fit$assignment$relation_gate_scope, "SINGLE_PARENT_DEGENERATE_EXEMPT")
    expect_equal(fit$predictive_loglik_matrix[1L, "FAM002"], fit$paternal_half_sib_loglik_matrix[1L, "FAM002"])
    if (reuse) {
      expect_equal(fit$assignment$resolution_gap_log_bf, 0, tolerance = 1e-12)
      expect_match(fit$assignment$reject_reason, "shared_parent_unresolved;", fixed = TRUE)
    } else {
      expect_true(is.na(fit$assignment$resolution_gap_log_bf))
      expect_identical(fit$assignment$status, "ASSIGNED")
    }
  }
})

test_that("IBS diagnostics use the scored families when a zero-parent record has no evidence", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 4, n_snps = 150, n_offspring_per_family = 4,
    n_ref_sibs_per_family = 3, n_unknown = 6, seed = 173
  ))
  parents <- sim$parents
  parents[1L, c("sire_id", "dam_id")] <- NA_character_
  for (missing in c(FALSE, TRUE)) {
    g <- sim$genotype
    refs <- sim$ref_sibs
    first <- refs$family_id == parents$family_id[1L]
    if (missing) {
      g[refs$individual_id[first], ] <- NA_integer_
    } else {
      refs$weight[first] <- 0
    }
    for (backend in c("cpp", "R")) {
      fit <- suppressMessages(assign_families(
        g, parents = parents, ref_sibs = refs, test_ids = c("FAM001_OFF1", "FAM002_OFF1"),
        reference_policy = "none", backend = backend
      ))
      expect_setequal(colnames(fit$score_matrix), parents$family_id[-1L])
      expect_identical(dimnames(fit$ibs_matrix), dimnames(fit$score_matrix))
      expect_true(is.finite(fit$ibs_matrix["FAM002_OFF1", "FAM002"]))
      expect_false(any(fit$assignment$assigned_family == parents$family_id[1L]))
    }
  }
})
