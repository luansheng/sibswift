# test-scenario-contract.R — Machine-executable scenario and state contract

.scenario_contract <- function() {
  path <- system.file(
    "extdata",
    "scenario-contract.csv",
    package = test_pkg_name() # nolint: object_usage_linter. # helper fn
  )
  if (!nzchar(path)) {
    path <- testthat::test_path(
      "..",
      "..",
      "inst",
      "extdata",
      "scenario-contract.csv"
    )
  }
  data.table::fread(
    path,
    na.strings = "NA",
    data.table = FALSE
  )
}

.expect_family_scenario <- function(families, scenario_id) {
  contract <- .scenario_contract()
  expected <- contract[contract$scenario_id == scenario_id, , drop = FALSE]
  testthat::expect_equal(nrow(expected), 1L)

  mapping <- c(
    expected_reference_status = "status",
    expected_genetic_status = "genetic_status",
    expected_label_status = "label_status",
    expected_relationship_status = "relationship_status",
    expected_assignment_ready = "assignment_ready"
  )
  for (contract_field in names(mapping)) {
    expected_value <- expected[[contract_field]][[1L]]
    if (!is.na(expected_value)) {
      observed <- families[[mapping[[contract_field]]]]
      if (is.logical(expected_value)) {
        testthat::expect_true(all(observed == expected_value))
      } else {
        testthat::expect_true(all(observed == as.character(expected_value)))
      }
    }
  }
  invisible(expected)
}

test_that("scenario contract has a stable schema and controlled vocabulary", {
  contract <- .scenario_contract()
  required <- c(
    "contract_version",
    "scenario_id",
    "scope",
    "reference_composition",
    "true_relationship",
    "registration_state",
    "identifiability",
    "expected_reference_status",
    "expected_genetic_status",
    "expected_label_status",
    "expected_relationship_status",
    "expected_assignment_ready",
    "expected_static_status",
    "expected_static_reason_class",
    "required_action",
    "implementation_level"
  )

  expect_identical(names(contract), required)
  expect_true(nrow(contract) >= 25L)
  expect_false(anyNA(contract$scenario_id))
  expect_identical(anyDuplicated(contract$scenario_id), 0L)
  expect_true(all(contract$contract_version == 1L))
  expect_true(all(contract$scope %in% c("REFERENCE", "TEST", "COHORT", "PREFLIGHT")))
  expect_true(all(contract$implementation_level %in% c(
    "FORMAL",
    "DIAGNOSTIC",
    "RESEARCH",
    "UNSUPPORTED",
    "M0"
  )))
  expect_true(all(stats::na.omit(contract$expected_assignment_ready) %in% c(TRUE, FALSE)))
})

test_that("scenario contract locks complete and parent-only reference semantics", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 200,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 20260731L
  ))
  complete <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 20L
  ))
  unverified <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    ref_sibs = NULL,
    min_effective_markers = 20L
  ))
  externally_trusted <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    ref_sibs = NULL,
    min_effective_markers = 20L,
    allow_unverified_parents = TRUE
  ))

  .expect_family_scenario(complete$families, "REF_2P_1O_CLEAN")
  .expect_family_scenario(unverified$families, "REF_2P_0O_UNVERIFIED")
  .expect_family_scenario(externally_trusted$families, "REF_2P_0O_EXTERNAL")
})

test_that("scenario contract locks structurally unidentifiable single-parent records", {
  # Design 3.3.1 (adjudication of 2026-10-08, Q1): external trust is recorded
  # -- the reference does clear the record, and the reference check says so -- but it
  # cannot separate a one-parent record's full-sib model from the
  # corresponding half-sib model, so `assignment_ready` stays FALSE for the
  # same reason a `1P+0O` record never binds anywhere else.
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 20260803L
  ))
  one_parent <- sim$parents
  one_parent$dam_id <- NA_character_
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = one_parent,
    ref_sibs = NULL,
    min_effective_markers = 20L,
    allow_unverified_parents = TRUE
  ))

  .expect_family_scenario(ref_check$families, "REF_1P_0O_EXTERNAL")
  expect_true(all(ref_check$families$external_authorised))
  expect_false(any(ref_check$families$assignment_ready))
})

test_that("scenario contract locks incomplete and reference-sibling-only fail-closed semantics", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 20260801L
  ))
  one_parent <- sim$parents
  one_parent$dam_id <- NA_character_
  one_parent_two_ref_sibs <- sim$ref_sibs[
    ave(
      seq_len(nrow(sim$ref_sibs)),
      sim$ref_sibs$family_id,
      FUN = seq_along
    ) <= 2L, ,
    drop = FALSE
  ]
  one_ref_sib <- sim$ref_sibs[!duplicated(sim$ref_sibs$family_id), , drop = FALSE]
  one_parent_supported <- suppressMessages(sibswift_check_references(
    sim$genotype,
    one_parent,
    one_parent_two_ref_sibs,
    min_effective_markers = 20L
  ))
  one_parent_provisional <- suppressMessages(sibswift_check_references(
    sim$genotype,
    one_parent,
    one_ref_sib,
    min_effective_markers = 20L
  ))
  ref_sib_only_one <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = one_ref_sib,
    min_effective_markers = 20L
  ))
  ref_sib_only_three <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    min_effective_markers = 20L
  ))

  .expect_family_scenario(one_parent_supported$families, "REF_1P_2O_CLEAN")
  .expect_family_scenario(one_parent_provisional$families, "REF_1P_1O_PROVISIONAL")
  .expect_family_scenario(ref_sib_only_one$families, "REF_0P_1O")
  .expect_family_scenario(ref_sib_only_three$families, "REF_0P_3O_FS")
})

test_that("scenario contract locks strong 0P+2O full-sib evidence as provisional", {
  set.seed(20260802L)
  n_marker <- 1000L
  sire <- stats::rbinom(n_marker, 2L, 0.5)
  dam <- stats::rbinom(n_marker, 2L, 0.5)
  offspring <- replicate(2L, {
    stats::rbinom(n_marker, 1L, sire / 2) +
      stats::rbinom(n_marker, 1L, dam / 2)
  })
  genotype <- t(offspring)
  rownames(genotype) <- c("A1", "A2")
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = rownames(genotype),
    family_id = "F1",
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype,
    parents = NULL,
    ref_sibs = ref_sibs,
    population_af = rep(0.5, n_marker),
    ref_sib_contamination = 0,
    tau_bundle_bf = log(10),
    min_effective_markers = 20L
  ))

  .expect_family_scenario(ref_check$families, "REF_0P_2O_FS")
})
