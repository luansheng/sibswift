# QUAL-ASG-002: 1P+0O diagnostic token and zero-parent guard.

.single_parent_fixture <- function(n_snps = 80L) {
  suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = n_snps,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 0,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 4242L
  ))
}

.single_parent_test_ids <- function(sim) {
  grep("_OFF", rownames(sim$genotype), value = TRUE)
}

.single_parent_control <- list(
  min_effective_markers = 20L,
  cluster_self_only = FALSE,
  single_parent_cluster_check = FALSE
)

test_that("1P+0O missing sire uses the specific diagnostic token", {
  sim <- .single_parent_fixture()
  parents <- sim$parents
  parents$sire_id[parents$family_id == "FAM001"] <- NA_character_
  test_ids <- .single_parent_test_ids(sim)

  result <- suppressMessages(sibswift_assign(
    sim$genotype, parents, ref_sibs = NULL, test_ids = test_ids,
    reference_policy = "none", backend = "R", n_cores = 1L,
    control = .single_parent_control
  ))

  assigned <- result$assignment[result$assignment$status == "ASSIGNED", ]
  rejected <- result$assignment[result$assignment$status == "REJECT", ]
  expect_identical(unique(assigned$assigned_family), "FAM002")
  expect_identical(nrow(rejected), 5L)
  expect_true(all(rejected$top1_family == "FAM001"))
  expect_true(all(rejected$top1_log_bf > 0))
  expect_true(all(grepl(
    "single_parent_without_offspring_evidence;", rejected$reject_reason,
    fixed = TRUE
  )))
  expect_false(any(grepl(
    "reference_family_not_ready;", rejected$reject_reason, fixed = TRUE
  )))

  row <- result$reference_family_table[
    result$reference_family_table$family_id == "FAM001", , drop = FALSE
  ]
  expect_identical(row$reference_composition, "1P+0O")
  expect_false(row$assignment_ready)
  expect_identical(row$qualification_tier, "PARENT_OFFSPRING_EVIDENCE")
})

test_that("1P+0O missing dam is symmetric", {
  sim <- .single_parent_fixture()
  parents <- sim$parents
  parents$dam_id[parents$family_id == "FAM001"] <- NA_character_
  test_ids <- .single_parent_test_ids(sim)

  result <- suppressMessages(sibswift_assign(
    sim$genotype, parents, ref_sibs = NULL, test_ids = test_ids,
    reference_policy = "none", backend = "R", n_cores = 1L,
    control = .single_parent_control
  ))

  rejected <- result$assignment[result$assignment$status == "REJECT", ]
  expect_identical(nrow(rejected), 5L)
  expect_true(all(rejected$top1_family == "FAM001"))
  expect_true(all(rejected$top1_log_bf > 0))
  expect_true(all(grepl(
    "single_parent_without_offspring_evidence;", rejected$reject_reason,
    fixed = TRUE
  )))
  expect_false(any(grepl(
    "reference_family_not_ready;", rejected$reject_reason, fixed = TRUE
  )))
})

test_that("1P+1O makes the same family assignment-ready", {
  sim <- .single_parent_fixture(n_snps = 120L)
  parents <- sim$parents
  parents$sire_id[parents$family_id == "FAM001"] <- NA_character_
  test_ids <- .single_parent_test_ids(sim)

  result <- suppressMessages(sibswift_assign(
    sim$genotype, parents, ref_sibs = sim$ref_sibs, test_ids = test_ids,
    reference_policy = "none", backend = "R", n_cores = 1L,
    control = .single_parent_control
  ))

  expect_identical(nrow(result$assignment), length(test_ids))
  expect_true(all(result$assignment$status == "ASSIGNED"))
  row <- result$reference_family_table[
    result$reference_family_table$family_id == "FAM001", , drop = FALSE
  ]
  expect_identical(row$reference_composition, "1P+1O")
  expect_true(row$assignment_ready)
  expect_identical(row$qualification_tier, "FORMAL")
})

test_that("strict external trust still leaves 1P+0O unbindable", {
  sim <- .single_parent_fixture()
  parents <- sim$parents
  parents$sire_id[parents$family_id == "FAM001"] <- NA_character_
  test_ids <- .single_parent_test_ids(sim)

  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype, parents = parents, ref_sibs = NULL,
    population_af = NULL, error_rate = 0.001,
    min_effective_markers = 20L, allow_unverified_parents = TRUE
  ))
  family <- ref_check$families
  expect_identical(
    family$reference_composition[family$family_id == "FAM001"], "1P+0O"
  )
  expect_false(family$assignment_ready[family$family_id == "FAM001"])
  expect_true(family$assignment_ready[family$family_id == "FAM002"])

  result <- suppressMessages(sibswift_assign(
    sim$genotype, parents, ref_sibs = NULL, test_ids = test_ids,
    reference_check = ref_check, reference_policy = "strict",
    backend = "R", n_cores = 1L, control = .single_parent_control
  ))
  rejected <- result$assignment[result$assignment$status == "REJECT", ]
  expect_identical(nrow(rejected), 5L)
  expect_true(all(rejected$top1_family == "FAM001"))
  expect_true(all(grepl(
    "single_parent_without_offspring_evidence;", rejected$reject_reason,
    fixed = TRUE
  )))
  expect_true(all(
    result$assignment$assigned_family[
      result$assignment$status == "ASSIGNED"
    ] == "FAM002"
  ))
})

test_that("single_parent_cluster_check does not change 1P+0O", {
  sim <- .single_parent_fixture()
  parents <- sim$parents
  parents$sire_id[parents$family_id == "FAM001"] <- NA_character_
  test_ids <- .single_parent_test_ids(sim)

  for (enabled in c(TRUE, FALSE)) {
    control <- .single_parent_control
    control$single_parent_cluster_check <- enabled
    result <- suppressMessages(sibswift_assign(
      sim$genotype, parents, ref_sibs = NULL, test_ids = test_ids,
      reference_policy = "none", backend = "R", n_cores = 1L,
      control = control
    ))
    rejected <- result$assignment[result$assignment$status == "REJECT", ]
    expect_identical(nrow(rejected), 5L, info = paste("enabled =", enabled))
    expect_true(all(grepl(
      "single_parent_without_offspring_evidence;", rejected$reject_reason,
      fixed = TRUE
    )))
  }
})

test_that("zero-row parents give an actionable none-policy error", {
  sim <- .single_parent_fixture()
  empty_parents <- data.frame(
    family_id = character(), sire_id = character(), dam_id = character(),
    stringsAsFactors = FALSE
  )
  expect_error(
    suppressMessages(sibswift_assign(
      sim$genotype, empty_parents, ref_sibs = NULL,
      test_ids = .single_parent_test_ids(sim),
      reference_policy = "none", backend = "R", n_cores = 1L,
      control = .single_parent_control
    )),
    "At least one parent family or reference-sibling family is required"
  )
})

test_that("reject_reasons keeps the generic and single-parent tokens separate", {
  reject_reasons <- getFromNamespace(".reject_reasons", test_pkg_name())
  context <- list(
    min_effective = 10L, tau_known = 0, tau_gap = 1, max_conflict = 0.1
  )
  common <- list(
    conditional_score = 1, effective = 10L, family_identifiable = TRUE,
    score_gap = 2, conflict = 0, conflict_effective = 10L, context = context
  )
  expect_identical(
    do.call(reject_reasons, c(common, list(assignment_ready = FALSE))),
    "reference_family_not_ready;"
  )
  expect_identical(
    do.call(reject_reasons, c(common, list(
      assignment_ready = FALSE, single_parent_no_offspring = TRUE
    ))),
    "single_parent_without_offspring_evidence;"
  )
})

test_that("six-family missing-sire and missing-dam fixtures reproduce 20/30", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 6, n_snps = 120, n_offspring_per_family = 5,
    n_ref_sibs_per_family = 0, n_unknown = 6,
    missing_rate = 0, error_rate = 0, seed = 4242L
  ))
  test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
  known <- !grepl("^UNKNOWN", test_ids)
  for (side in c("sire", "dam")) {
    parents <- sim$parents
    parents[[paste0(side, "_id")]][
      parents$family_id %in% c("FAM001", "FAM004")
    ] <- NA_character_
    result <- suppressMessages(sibswift_assign(
      sim$genotype, parents, ref_sibs = NULL, test_ids = test_ids,
      reference_policy = "none", backend = "R", n_cores = 1L,
      control = .single_parent_control
    ))
    a <- result$assignment
    expect_identical(sum(a$status == "ASSIGNED"), 20L, info = side)
    expect_identical(sum(a$status == "REJECT" & known), 10L, info = side)
    expect_identical(sum(a$status == "REJECT" & !known), 6L, info = side)
    rejected_known <- a[a$status == "REJECT" & known, ]
    expect_true(all(rejected_known$top1_family ==
                      sub("_OFF.*$", "", rejected_known$individual_id)))
    expect_true(all(grepl(
      "single_parent_without_offspring_evidence;",
      rejected_known$reject_reason, fixed = TRUE
    )))
    expect_false(any(grepl(
      "reference_family_not_ready;", rejected_known$reject_reason, fixed = TRUE
    )))
  }
})
