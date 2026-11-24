# test-relationship-competition.R — Full-family FS/PHS/MHS/U competition

.relationship_test_scenario <- function(seed = 20260728L, n_ref_sibs = 3L) {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 8,
    n_snps = 300,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = n_ref_sibs,
    n_unknown = 8,
    n_unknown_families = 2,
    n_shared_sire_families = 1,
    n_shared_dam_families = 1,
    seed = seed
  ))
  held_out <- c("FAM002", "FAM003")
  parents <- sim$parents[!sim$parents$family_id %in% held_out, , drop = FALSE]
  ref_sibs <- sim$ref_sibs[!sim$ref_sibs$family_id %in% held_out, , drop = FALSE]
  test_ids <- grep("_OFF|^UNKNOWN", names(sim$true_labels), value = TRUE)
  parent_ids <- unique(c(parents$sire_id, parents$dam_id))
  reference_ids <- unique(c(parent_ids, ref_sibs$individual_id))
  family <- sub("_OFF.*$", "", test_ids)
  group <- ifelse(
    grepl("^UNKNOWN", test_ids),
    "unknown",
    ifelse(
      family == "FAM002",
      "shared_sire",
      ifelse(family == "FAM003", "shared_dam", "known_full_sib")
    )
  )
  list(
    genotype = sim$genotype[c(reference_ids, test_ids), , drop = FALSE],
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    truth = data.frame(
      individual_id = test_ids,
      family = family,
      group = group,
      stringsAsFactors = FALSE
    )
  )
}

test_that("single-parent-only evidence is structurally non-identifiable and never binds", {
  genotype <- matrix(
    c(
      0, 1, 2, 0,
      0, 1, 1, 0
    ),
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

  expect_equal(
    result$predictive_loglik_matrix["T1", "F1"],
    result$paternal_half_sib_loglik_matrix["T1", "F1"],
    tolerance = 1e-12
  )
  # Design 4.6: this family's own half-sib column is not one of its competing
  # alternatives, so the relation check compares the unknown-source explanation
  # against it instead of the family with itself. The old exact zero was an
  # artefact of that self-comparison; a positive gap is the informative reading.
  expect_gt(result$relation_gap_matrix["T1", "F1"], 0)
  expect_identical(
    result$assignment$relation_gate_scope,
    "SINGLE_PARENT_DEGENERATE_EXEMPT"
  )
  expect_identical(
    result$reference_family_table$reference_composition,
    "1P+0O"
  )
  expect_identical(
    result$reference_family_table$qualification_tier,
    "PARENT_OFFSPRING_EVIDENCE"
  )
  expect_false(result$reference_family_table$assignment_ready)
  # Design 3.3.1: a single parent without offspring evidence never carries a
  # label, so with no other family in the reference the run reports the empty
  # reference rather than a relationship verdict.
  expect_identical(result$params$eligible_family_count, 0L)
  expect_identical(result$assignment$status, "REJECT")
  expect_match(
    result$assignment$reject_reason,
    "no_eligible_reference"
  )
})

test_that("relationship alternatives are searched across every family", {
  full_sib <- matrix(
    c(8, 7),
    nrow = 1,
    dimnames = list("T1", c("F1", "F2"))
  )
  paternal <- matrix(
    c(2, 10),
    nrow = 1,
    dimnames = dimnames(full_sib)
  )
  maternal <- matrix(
    c(1, 3),
    nrow = 1,
    dimnames = dimnames(full_sib)
  )
  alternative <- .relationship_alternative(
    full_sib,
    paternal,
    maternal,
    unknown_loglik = c(T1 = 0)
  )

  expect_identical(unname(alternative$relationship), "PHS")
  expect_identical(unname(alternative$family_id), "F2")
  expect_equal(alternative$relation_gap["T1", "F1"], -2)
})

test_that("near-tied relationship alternatives use stable hypothesis order", {
  full_sib <- matrix(
    8,
    nrow = 1,
    dimnames = list("T1", "F1")
  )
  paternal <- matrix(
    7,
    nrow = 1,
    dimnames = dimnames(full_sib)
  )
  maternal <- paternal + 10 * .Machine$double.eps
  alternative <- .relationship_alternative(
    full_sib,
    paternal,
    maternal,
    unknown_loglik = c(T1 = 0)
  )

  expect_identical(unname(alternative$relationship), "PHS")
  expect_identical(unname(alternative$family_id), "F1")
})

test_that("full-family relationship competition rejects held-out half-sibs", {
  scenario <- .relationship_test_scenario()
  result <- suppressMessages(sibswift_assign(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    reference_policy = "none",
    backend = "cpp"
  ))
  truth <- scenario$truth
  half_sib <- truth$group %in% c("shared_sire", "shared_dam")
  known <- truth$group == "known_full_sib"
  assignment <- result$assignment[
    match(truth$individual_id, result$assignment$individual_id),
    ,
    drop = FALSE
  ]
  expect_true(all(assignment$status[half_sib] == "REJECT"))
  expect_true(all(grepl("half_sib_like", assignment$reject_reason[half_sib])))
  expect_true(all(assignment$status[known] == "ASSIGNED"))
  expect_identical(assignment$assigned_family[known], truth$family[known])
})

test_that("R and compiled relationship likelihoods are numerically equivalent", {
  scenario <- .relationship_test_scenario(seed = 20260729L)
  run <- function(backend) {
    suppressMessages(sibswift_assign(
      genotype = scenario$genotype,
      parents = scenario$parents,
      ref_sibs = scenario$ref_sibs,
      test_ids = scenario$test_ids,
      reference_policy = "none",
      backend = backend
    ))
  }

  expected <- run("R")
  observed <- run("cpp")
  expect_equal(
    observed$paternal_half_sib_loglik_matrix,
    expected$paternal_half_sib_loglik_matrix,
    tolerance = 1e-9
  )
  expect_equal(
    observed$maternal_half_sib_loglik_matrix,
    expected$maternal_half_sib_loglik_matrix,
    tolerance = 1e-9
  )
  expect_equal(
    observed$relation_gap_matrix,
    expected$relation_gap_matrix,
    tolerance = 1e-9
  )
  expect_identical(
    observed$assignment[c("assigned_family", "status", "reject_reason")],
    expected$assignment[c("assigned_family", "status", "reject_reason")]
  )
})
