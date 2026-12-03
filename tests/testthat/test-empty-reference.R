testthat::skip_on_cran()
# ============================================================================
# test-empty-reference.R — Structured rejection when no registered family is
# eligible for scoring.
#
# Contract under test: a legally formed input whose reference check leaves no
# family available for formal assignment returns a structurally complete
# `sibswift_result` instead of aborting. Input errors must still abort. X/L
# candidate diagnostics must not be skipped. Enabling Raw Joint must not change
# the published output.
# ============================================================================

# The X/L constructions below need one package-internal helper. Binding it from
# the namespace keeps this file runnable both under `pkgload::load_all()` and
# against an installed package (the sibling X/L test files call the helper
# directly and therefore only run in the dev loop).
.build_candidate_parents <- get(
  ".build_candidate_parents",
  envir = asNamespace(test_pkg_name()),
  inherits = FALSE
)

.empty_ref_test_ids <- function(genotype) {
  c(
    grep("_OFF", rownames(genotype), value = TRUE),
    grep("^UNKNOWN", rownames(genotype), value = TRUE)
  )
}

# Fixed counterexample: three registered families, 140 markers, no usable
# reference sibling, 12 known-origin offspring and six unknown-origin individuals.
.empty_ref_counterexample <- function() {
  suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 140,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 0,
    n_unknown = 6,
    n_unknown_families = 2,
    seed = 203
  ))
}

.empty_ref_decision_columns <- c(
  "individual_id", "assigned_family", "status", "reject_reason"
)

# Local parent-object constructor (same shape as helper-package.R's
# make_parents_object, kept local so this file can corrupt genotypes).
.empty_ref_parents_object <- function(genotype, family_id, sire_id, dam_id) {
  entries <- lapply(seq_along(family_id), function(i) {
    list(
      family_id = family_id[i],
      sire_id = sire_id[i],
      dam_id = dam_id[i],
      sire_geno = genotype[sire_id[i], ],
      dam_geno = genotype[dam_id[i], ]
    )
  })
  names(entries) <- family_id
  class(entries) <- "sibswift_parents"
  entries
}

.empty_ref_repo_root <- function() {
  candidates <- c(
    file.path(testthat::test_path(), "..", ".."),
    file.path(testthat::test_path(), "..", "..", ".."),
    getwd()
  )
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "DESCRIPTION"))) {
      return(normalizePath(candidate, mustWork = TRUE))
    }
  }
  NULL
}

test_that("the fixed counterexample returns a complete structured rejection", {
  sim <- .empty_ref_counterexample()
  test_ids <- .empty_ref_test_ids(sim$genotype)

  expect_length(test_ids, 18L)
  expect_identical(sum(grepl("^UNKNOWN", test_ids)), 6L)

  result <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = test_ids))

  expect_s3_class(result, "sibswift_result")

  assignment <- result$assignment
  expect_identical(nrow(assignment), length(test_ids))
  expect_identical(assignment$individual_id, test_ids)
  expect_true(all(assignment$status == "REJECT"))
  # Design 2.5 (2026-09-16 revision): the package-wide rejection convention is
  # the literal `"REJECT"`, so `assigned_family == "REJECT"` filters keep
  # working; only the family-derived score columns are `NA`.
  expect_identical(unique(assignment$assigned_family), "REJECT")
  expect_true(all(grepl(
    "no_eligible_reference;", assignment$reject_reason, fixed = TRUE
  )))

  # Design 2.5 (2026-10-10 revision) / 4.6.3: the three `2P+0O` records are
  # scorable candidates, so the run is scored and diagnosed even though no
  # family may carry a label. `N x 0` now belongs to a reference with no
  # scorable candidate at all, and this is not one.
  expect_identical(
    unique(result$reference_family_table$family_id),
    c("FAM001", "FAM002", "FAM003")
  )
  expect_true(all(
    result$reference_family_table$qualification_tier == "RESEARCH_CANDIDATE"
  ))
  for (matrix_name in c(
    "score_matrix", "conflict_matrix", "ibs_matrix",
    "conditional_score_matrix", "reliability_matrix",
    "predictive_loglik_matrix", "relation_gap_matrix"
  )) {
    matrix_value <- result[[matrix_name]]
    expect_identical(nrow(matrix_value), length(test_ids), info = matrix_name)
    expect_identical(colnames(matrix_value),
                     c("FAM001", "FAM002", "FAM003"), info = matrix_name)
    expect_identical(rownames(matrix_value), test_ids, info = matrix_name)
  }
  expect_identical(
    dimnames(result$score_matrix),
    dimnames(result$conditional_score_matrix)
  )

  # `topk` keeps the documented keyed-list shape, now with the candidate rows.
  expect_length(result$topk, length(test_ids))
  expect_true(all(vapply(result$topk, nrow, integer(1)) == 3L))
  expect_true(all(vapply(
    result$topk,
    function(x) "family_id" %in% names(x),
    logical(1)
  )))
  expect_true(all(vapply(
    result$topk,
    function(x) {
      setequal(as.character(x$family_id), c("FAM001", "FAM002", "FAM003"))
    },
    logical(1)
  )))

  # The rejection now says both things at once: the formal set is empty, and
  # the winner it ranked is a candidate that may not bind. The candidate-level
  # reason is no longer replaced by the empty-reference one.
  expect_true(all(grepl(
    "reference_family_not_ready;", assignment$reject_reason, fixed = TRUE
  )))
  expect_false(any(grepl(
    "no_supported_evidence;", assignment$reject_reason, fixed = TRUE
  )))
  # A refusal must not throw away the diagnostics that explain it.
  expect_true(all(result$assignment$top1_family %in%
                    c("FAM001", "FAM002", "FAM003")))
  expect_true(all(!is.na(result$assignment$top1_score)))
  expect_true(all(!is.na(result$assignment$family_gap_log_score)))
})

# The other side of the 2026-10-10 revision: with no scorable candidate at all
# the published shape is still `N x 0`, and the placeholder tokens the empty
# decision row writes are still replaced. `0P+1O` is the clean construction --
# the records carry no known parent, so they sit outside the section 4.6.3
# candidate mask, and the reference check clears none of them for assignment.
.empty_ref_no_candidate <- function() {
  suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 160,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 1,
    n_unknown = 6,
    n_unknown_families = 2,
    seed = 202
  ))
}

test_that("no scorable candidate keeps the N x 0 shape and the placeholder swap", {
  sim <- .empty_ref_no_candidate()
  test_ids <- .empty_ref_test_ids(sim$genotype)
  result <- suppressMessages(assign_families(sim$genotype, parents = NULL, ref_sibs = sim$ref_sibs,
                             test_ids = test_ids, backend = "R", control = list(min_effective_markers = 20)))

  expect_true(isTRUE(result$params$no_eligible_reference))
  expect_identical(result$params$eligible_family_count, 0L)
  expect_identical(nrow(result$reference_family_table), 0L)
  for (matrix_name in c(
    "score_matrix", "conflict_matrix", "ibs_matrix",
    "conditional_score_matrix"
  )) {
    expect_identical(
      dim(result[[matrix_name]]), c(length(test_ids), 0L),
      info = matrix_name
    )
  }
  expect_true(all(vapply(result$topk, nrow, integer(1)) == 0L))
  # The ref_check survives even though nothing is scorable.
  expect_identical(nrow(result$reference_check$families), 3L)

  unbound <- grepl("no_eligible_reference;", result$assignment$reject_reason,
                   fixed = TRUE)
  expect_true(any(unbound))
  # Nothing the empty decision row wrote survives: these rows say the formal
  # set is empty, not that the individual lacks evidence.
  expect_identical(
    unique(result$assignment$reject_reason[unbound]), "no_eligible_reference;"
  )
  expect_false(any(grepl("no_supported_evidence;",
                         result$assignment$reject_reason, fixed = TRUE)))
  expect_false(any(grepl("reference_family_not_ready;",
                         result$assignment$reject_reason, fixed = TRUE)))
})

test_that("a scored candidate that may not bind is never written as a label", {
  # The ruling of 2026-10-10 in one pair of readings: the same family is good
  # enough to rank first for its own offspring, and still may not carry the
  # label. If a later change collapses either half, this is where it shows.
  sim <- .empty_ref_counterexample()
  test_ids <- .empty_ref_test_ids(sim$genotype)
  result <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = test_ids))

  assignment <- result$assignment
  expect_identical(unique(assignment$status), "REJECT")
  expect_identical(unique(assignment$assigned_family), "REJECT")
  expect_identical(unique(assignment$assigned_node_type), "registered_cross")
  # Ranked first for its own offspring: the candidate really was scored.
  for (family in c("FAM001", "FAM002", "FAM003")) {
    rows <- grepl(paste0("^", family, "_OFF"), assignment$individual_id)
    expect_true(any(rows))
    expect_true(all(assignment$top1_family[rows] == family))
    expect_identical(unique(assignment$reference_family_status[rows]),
                     "INSUFFICIENT_INFORMATION")
  }
  # ... and yet no row of the published decisions carries a family id.
  expect_false(any(assignment$assigned_family %in% c("FAM001", "FAM002", "FAM003")))
})

test_that("the empty-reference result records the reference check and the new params", {
  sim <- .empty_ref_counterexample()
  test_ids <- .empty_ref_test_ids(sim$genotype)
  registered <- as.character(sim$parents$family_id)

  result <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = test_ids))

  expect_true(isTRUE(result$params$no_eligible_reference))
  expect_identical(result$params$eligible_family_count, 0L)

  # The ref_check must survive: the original registration records are retained.
  expect_identical(
    as.character(result$reference_check$families$family_id),
    registered
  )
  expect_true(all(!result$reference_check$families$assignment_ready))
  # Design 4.6.3: the zero-reference-sibling records are scored, so the published table
  # carries them -- with `assignment_ready = FALSE`, which is what keeps the
  # run at `eligible_family_count = 0L`.
  expect_identical(nrow(result$reference_family_table), 3L)
  expect_true(all(!result$reference_family_table$assignment_ready))
  expect_true(all(
    result$reference_family_table$joint_seed_source == "research_candidate"
  ))

  # The score columns are filled in: with candidates scored, an all-`NA` score
  # block would mean the diagnostics were thrown away rather than the run
  # being unable to produce them.
  score_columns <- intersect(
    c(
      "top1_family", "top1_score", "top1_log_bf",
      "top2_family", "top2_score", "top2_log_bf", "family_gap_log_score",
      "reliability"
    ),
    names(result$assignment)
  )
  expect_true(length(score_columns) > 0L)
  for (column in score_columns) {
    expect_false(all(is.na(result$assignment[[column]])), info = column)
  }
})

test_that("invalid inputs still abort on an otherwise empty reference", {
  sim <- .empty_ref_counterexample()
  test_ids <- .empty_ref_test_ids(sim$genotype)

  # Guard: the unperturbed object is exactly the empty-reference information
  # condition, so every error below is raised despite the empty reference and
  # is not being swallowed into a rejection result.
  baseline <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = test_ids))
  expect_identical(baseline$params$eligible_family_count, 0L)

  # Illegal individual ID.
  expect_error(
    suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = c(test_ids,
                       "NO_SUCH_INDIVIDUAL"))),
    "Test individuals not found in genotype matrix"
  )

  # Marker misalignment between the parent object and the genotype.
  misaligned_parents <- .empty_ref_parents_object(
    sim$genotype,
    family_id = as.character(sim$parents$family_id),
    sire_id = as.character(sim$parents$sire_id),
    dam_id = as.character(sim$parents$dam_id)
  )
  misaligned_parents[[1L]]$sire_geno <- misaligned_parents[[1L]]$sire_geno[-1L]
  expect_error(
    suppressMessages(assign_families(sim$genotype, parents = misaligned_parents, test_ids = test_ids)),
    "must contain all genotype markers"
  )

  # Illegal genotype encoding.
  illegal_encoding <- sim$genotype
  illegal_encoding[test_ids[1L], 1L] <- 7
  expect_error(
    suppressMessages(assign_families(illegal_encoding, parents = sim$parents, test_ids = test_ids)),
    "must use dosage encoding 0/1/2/NA"
  )

  # Duplicate individual ID.
  duplicated_ids <- sim$genotype
  rownames(duplicated_ids)[1L] <- rownames(duplicated_ids)[2L]
  expect_error(
    suppressMessages(assign_families(duplicated_ids, parents = sim$parents, test_ids = test_ids)),
    "must have unique, non-missing row names"
  )

  # Object misalignment: a reference-sibling object carrying another marker set.
  shifted <- sim$genotype
  colnames(shifted) <- c("SHIFTED", colnames(sim$genotype)[-ncol(sim$genotype)])
  misaligned_ref_sibs <- structure(
    sim$ref_sibs,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = shifted[sim$ref_sibs$individual_id, , drop = FALSE]
  )
  expect_error(
    suppressMessages(assign_families(sim$genotype, parents = sim$parents, ref_sibs = misaligned_ref_sibs,
                     test_ids = test_ids)),
    "must contain all genotype markers"
  )

  # The reference was never mutated into a rejection by any aborted call.
  after <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = test_ids))
  expect_identical(
    after$assignment[, .empty_ref_decision_columns],
    baseline$assignment[, .empty_ref_decision_columns]
  )
})

test_that("X candidates keep their NEW_MATING_CANDIDATE diagnostics", {
  # A registered, checked object with no eligible family, plus a test
  # individual whose true parents are unregistered but catalogued.
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 200,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 0,
    n_unknown = 6,
    n_unknown_families = 2,
    missing_rate = 0,
    error_rate = 0,
    seed = 203
  ))
  genotype <- sim$genotype
  set.seed(99)
  cross_child <- stats::rbinom(ncol(genotype), 1L, genotype["SIRE001", ] / 2) +
    stats::rbinom(ncol(genotype), 1L, genotype["DAM002", ] / 2)
  genotype <- rbind(genotype, CROSS1 = cross_child)
  storage.mode(genotype) <- "numeric"
  test_ids <- c(.empty_ref_test_ids(genotype), "CROSS1")

  catalog <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c("SIRE001", "DAM001", "SIRE002", "DAM002", "SIRE003", "DAM003"),
      role = c("SIRE", "DAM", "SIRE", "DAM", "SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )

  result <- suppressMessages(assign_families(genotype, parents = sim$parents, ref_sibs = NULL, test_ids = test_ids,
                             candidate_parents = catalog, population_af = rep(0.5, ncol(genotype)), control = list(
                               min_effective_markers = 50L)))

  expect_true(isTRUE(result$params$no_eligible_reference))
  expect_identical(result$params$eligible_family_count, 0L)
  # Design 4.6.3: the reference's own zero-reference-sibling records are scored too, so the
  # published matrix carries them alongside the X diagnosis. X still adds no
  # column here.
  expect_identical(colnames(result$score_matrix),
                   c("FAM001", "FAM002", "FAM003"))

  cross_row <- result$assignment[result$assignment$individual_id == "CROSS1", ]
  expect_identical(cross_row$status, "REJECT")
  expect_identical(cross_row$assigned_family, "REJECT")
  # Empty-reference token first, X diagnostic preserved after it.
  expect_identical(
    cross_row$reject_reason,
    "no_eligible_reference;new_mating_candidate;"
  )
  expect_identical(cross_row$assigned_node_type, "new_mating_candidate")
  expect_identical(cross_row$top1_family, "VIRTUAL:SIRE001xDAM002")
  expect_identical(cross_row$cross_sire_id, "SIRE001")
  expect_identical(cross_row$cross_dam_id, "DAM002")

  candidates <- result$new_mating_candidates
  expect_true(is.list(candidates))
  proposed <- as.character(candidates$candidates$proposed_family_id)
  expect_true("VIRTUAL:SIRE001xDAM002" %in% proposed)
  expect_identical(
    as.integer(candidates$n_examined),
    nrow(candidates$candidates)
  )
  # X diagnostics carry no business family label.
  expect_false(any(grepl("^VIRTUAL:", result$assignment$assigned_family)))
})

# ============================================================================
# CXR-2 (Codex independent acceptance 2026-09-17, P1): an empty formal
# reference must not rewrite the L provisional assignment
#
# A single 0P+2O family (the true dam only in the candidate catalog) checks as
# INSUFFICIENT_INFORMATION with an empty formal reference; the L candidate type
# still binds three offspring to F0 under the provisional rule of §4.6.2. The
# old implementation used the empty-reference normalization at the end to
# rewrite all three to REJECT indiscriminately, while adding just one
# **non-competing** scoreable family brought the same three offspring with the
# same BF back to ASSIGNED F0 -- the same genetic evidence decided by whether a
# reference exists. Empty-reference normalization must preserve the provisional
# assignment.
#
# Note: the old assertions (`status == "REJECT"`, `assigned_family == "REJECT"`)
# pinned exactly the defective behavior and have been rewritten to the fixed
# contract.
# ============================================================================

.empty_ref_latent_assign <- function(with_f1 = FALSE) {
  lines <- readLines(testthat::test_path("test-latent-parent-node.R"))
  helper_end <- grep("^test_that", lines)[1L] - 1L
  helpers <- new.env(parent = environment())
  eval(parse(text = paste(lines[seq_len(helper_end)], collapse = "\n")), helpers)
  sim <- helpers$.latent_sim(with_f1 = with_f1)
  keep <- sim$ref_sibs$individual_id != "A_F0_3"
  sim$ref_sibs <- sim$ref_sibs[keep, , drop = FALSE]
  helpers$.latent_assign(sim)
}

.empty_ref_latent_columns <- c(
  "individual_id", "top1_family", "status", "assigned_family",
  "assigned_node_type", "reject_reason"
)

test_that("CXR-2: an empty formal reference keeps the L provisional binding", {
  result <- .empty_ref_latent_assign()

  expect_true(isTRUE(result$params$no_eligible_reference))
  expect_identical(result$params$eligible_family_count, 0L)

  nodes <- result$latent_parent_nodes
  expect_identical(nrow(nodes), 1L)
  expect_identical(nodes$node_id, "LATENT:F0")
  expect_identical(nodes$family_id, "F0")
  expect_identical(nodes$known_parent_id, "D_TRUE")

  # The L diagnostic wins its own competition and keeps its provisional binding.
  expect_true(all(result$assignment$assigned_node_type == "latent_parent"))
  expect_true(all(result$assignment$top1_family == "LATENT:F0"))
  expect_true(all(result$assignment$status == "ASSIGNED"))
  expect_identical(unique(result$assignment$assigned_family), "F0")
  expect_identical(unique(result$assignment$reject_reason), "")
  # The provisional binding is visible in the reference check-derived label scope, not a
  # bare "REJECT" row.
  expect_false(any(is.na(result$assignment$label_evidence_scope)))
  expect_false(any(grepl(
    "no_eligible_reference;", result$assignment$reject_reason, fixed = TRUE
  )))
})

test_that("CXR-2: a non-competing reference cannot change the L decision", {
  # The same three offspring, the same L Bayes factors, with one extra
  # non-competing scorable family present. Every decision column must agree.
  without <- .empty_ref_latent_assign(with_f1 = FALSE)
  with_reference <- .empty_ref_latent_assign(with_f1 = TRUE)
  expect_false(isTRUE(with_reference$params$no_eligible_reference))

  target_ids <- paste0("T_F0_", 1:3)
  left <- without$assignment[
    match(target_ids, without$assignment$individual_id),
    .empty_ref_latent_columns
  ]
  right <- with_reference$assignment[
    match(target_ids, with_reference$assignment$individual_id),
    .empty_ref_latent_columns
  ]
  expect_identical(left, right)
  # Guard: the comparison is not vacuous -- the shared evidence is the same
  # positive L Bayes factor in both arms (equal within floating-point noise).
  expect_equal(
    without$assignment$top1_log_bf[
      match(target_ids, without$assignment$individual_id)
    ],
    with_reference$assignment$top1_log_bf[
      match(target_ids, with_reference$assignment$individual_id)
    ],
    tolerance = 1e-8
  )
  expect_true(all(
    without$assignment$top1_log_bf[
      match(target_ids, without$assignment$individual_id)
    ] > 0
  ))
  expect_identical(left$top1_family, rep("LATENT:F0", 3L))
})

# An unrelated zero-reference-sibling record must not alter the Static L decision.
.empty_ref_latent_probe <- function(unrelated = FALSE) {
  lines <- readLines(testthat::test_path("test-latent-parent-node.R"))
  helper_end <- grep("^test_that", lines)[1L] - 1L
  helpers <- new.env(parent = environment())
  eval(parse(text = paste(lines[seq_len(helper_end)], collapse = "\n")), helpers)
  sim <- helpers$.latent_sim()
  sim$ref_sibs <- sim$ref_sibs[sim$ref_sibs$individual_id != "A_F0_3", , drop = FALSE]
  # Both arms declare F0 identically; the only difference is whether that
  # `2P+0O` record exists.
  sim$parents <- data.frame(
    family_id = "F0",
    sire_id = NA_character_,
    dam_id = NA_character_,
    stringsAsFactors = FALSE
  )
  if (unrelated) {
    set.seed(41L)
    marker_ids <- names(sim$population_af)
    sim$genotype <- rbind(sim$genotype, matrix(
      stats::rbinom(2L * length(marker_ids), 2L, sim$population_af),
      nrow = 2L,
      dimnames = list(c("S9", "D9"), marker_ids)
    ))
    sim$parents <- rbind(sim$parents, data.frame(
      family_id = "F9",
      sire_id = "S9",
      dam_id = "D9",
      stringsAsFactors = FALSE
    ))
  }
  list(sim = sim, helpers = helpers)
}

test_that("PR41-P1: an unrelated 2P+0O record leaves the L decision untouched", {
  without <- .empty_ref_latent_probe(unrelated = FALSE)
  with_record <- .empty_ref_latent_probe(unrelated = TRUE)
  left <- without$helpers$.latent_assign(without$sim)
  right <- with_record$helpers$.latent_assign(with_record$sim)

  # The new behavior decided on 2026-10-10: this record is scored and enters
  # diagnostics as usual, but it neither writes `family_id` nor enters the
  # formal assignable set.
  expect_true("F9" %in% colnames(right$score_matrix))
  candidate <- right$reference_family_table[
    right$reference_family_table$family_id == "F9", ,
    drop = FALSE
  ]
  expect_identical(candidate$qualification_tier, "RESEARCH_CANDIDATE")
  expect_false(candidate$assignment_ready)
  expect_false(any(right$assignment$assigned_family == "F9", na.rm = TRUE))

  # Additive contract: every column decision for T_F0 is value-for-value
  # identical to the case without this record.
  target_ids <- paste0("T_F0_", 1:3)
  expect_identical(
    left$assignment[
      match(target_ids, left$assignment$individual_id),
      .empty_ref_latent_columns
    ],
    right$assignment[
      match(target_ids, right$assignment$individual_id),
      .empty_ref_latent_columns
    ]
  )
  # The L candidate type itself: identity columns are value-for-value
  # identical, and both arms pass the admission line (corrected BF > 0).
  identity_columns <- c(
    "node_id", "family_id", "known_role", "known_parent_id", "n_ref_sibs",
    "conflict_rate"
  )
  expect_identical(
    left$latent_parent_nodes[, identity_columns, drop = FALSE],
    right$latent_parent_nodes[, identity_columns, drop = FALSE]
  )
  expect_gt(right$latent_parent_nodes$corrected_log_bf, 0)
  # Numeric columns do move, and this is an existing property rather than
  # something this change introduced: the two banded parents of that record
  # enter the search pool of 0P parent combinations
  # (`R/reference_check.R`'s `.parent_search_pools()` ->
  # `.zero_p_candidate_grid()`), so `n_examined` grows -> the
  # `log(n_examined)` penalty grows -> the corrected BF shrinks (55.2 -> 34.5 in
  # this example, still far above 0). The search pool is determined by the input
  # `parents` and the candidate catalog, independent of whether research
  # candidates are scored; `R/reference_check.R` is also unchanged here.
  expect_gt(
    right$latent_parent_nodes$n_examined,
    left$latent_parent_nodes$n_examined
  )
  expect_lt(
    right$latent_parent_nodes$corrected_log_bf,
    left$latent_parent_nodes$corrected_log_bf
  )
  # Neither arm is a no-op: L was built and bound in both.
  expect_identical(left$latent_parent_nodes$node_id, "LATENT:F0")
  expect_true(all(left$assignment$assigned_node_type == "latent_parent"))
  expect_identical(unique(left$assignment$assigned_family), "F0")
  expect_true(all(right$assignment$assigned_node_type == "latent_parent"))
  expect_identical(unique(right$assignment$assigned_family), "F0")
  # The formal assignable set is empty in both arms: the extra record is only
  # scoreable, not bindable.
  expect_true(isTRUE(left$params$no_eligible_reference))
  expect_true(isTRUE(right$params$no_eligible_reference))
  expect_identical(left$params$eligible_family_count, 0L)
  expect_identical(right$params$eligible_family_count, 0L)
})

test_that("print, summary, serialization and plots handle the empty result", {
  sim <- .empty_ref_counterexample()
  test_ids <- .empty_ref_test_ids(sim$genotype)
  result <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = test_ids))

  # print() writes through the message stream (cli), not stdout.
  printed <- capture.output(print(result), type = "message")
  expect_true(any(grepl("Not assigned (REJECT): 18", printed, fixed = TRUE)))
  expect_true(any(grepl("Assigned: 0", printed, fixed = TRUE)))
  expect_true(grepl(
    "Not assigned includes UNKNOWN controls",
    paste(printed, collapse = " "),
    fixed = TRUE
  ))
  # Design 4.6.3: the three candidates are scored, so the summary reports them.
  expect_true(any(grepl("Scored family columns: 3", printed, fixed = TRUE)))

  expect_no_error(summary(result))

  round_tripped <- unserialize(serialize(result, NULL))
  expect_identical(round_tripped, result)

  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(result, path)
  expect_identical(readRDS(path), result)

  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_score_distribution(result), "ggplot")
  expect_s3_class(plot_topk(result, test_ids[1L]), "ggplot")
  expect_s3_class(plot_rejection_diagnostics(result), "ggplot")
})

test_that("partial ineligibility keeps the previous behaviour", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 250,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 3,
    n_unknown = 2,
    missing_rate = 0,
    error_rate = 0
  ))
  # FAM003 loses all reference siblings -> INSUFFICIENT_INFORMATION; FAM001/FAM002 pass.
  keep <- sim$ref_sibs$family_id != "FAM003"
  ref_sibs <- structure(
    sim$ref_sibs[keep, , drop = FALSE],
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = sim$genotype[sim$ref_sibs$individual_id[keep], , drop = FALSE]
  )

  result <- suppressMessages(assign_families(
    sim$genotype, sim$parents, ref_sibs, top_k = 3
  ))

  # Design 2.5 adds the two params only to the zero-family result; a partially
  # eligible reference keeps the previous `params` shape.
  expect_false(isTRUE(result$params$no_eligible_reference))
  expect_false("eligible_family_count" %in% names(result$params))
  # Design 4.6.3: the family without reference siblings is scored as a research candidate, so
  # it keeps its scored column and its row in the published table, and it may
  # not be written into `assigned_family`.
  expect_identical(nrow(result$reference_family_table), 3L)
  expect_identical(
    colnames(result$score_matrix),
    c("FAM001", "FAM002", "FAM003")
  )
  candidate <- result$reference_family_table[
    result$reference_family_table$family_id == "FAM003", ]
  expect_identical(candidate$qualification_tier, "RESEARCH_CANDIDATE")
  expect_false(candidate$assignment_ready)
  expect_false(any(result$assignment$assigned_family == "FAM003", na.rm = TRUE))
  expect_true(all(grepl(
    "reference_family_not_ready;",
    result$assignment$reject_reason[
      grepl("^FAM003_OFF", result$assignment$individual_id)
    ],
    fixed = TRUE
  )))
  expect_true(all(result$assignment$status %in% c("ASSIGNED", "REJECT")))
  expect_true(any(result$assignment$status == "ASSIGNED"))
  expect_true(all(
    result$assignment$reject_reason[
      result$assignment$status == "ASSIGNED"
    ] == ""
  ))
  expect_false(any(grepl(
    "no_eligible_reference;",
    result$assignment$reject_reason,
    fixed = TRUE
  )))
})

test_that("a single test individual keeps the empty-reference contract", {
  sim <- .empty_ref_counterexample()
  single <- .empty_ref_test_ids(sim$genotype)[1L]

  result <- suppressMessages(assign_families(sim$genotype, parents = sim$parents, test_ids = single))
  expect_s3_class(result, "sibswift_result")
  expect_identical(nrow(result$assignment), 1L)
  expect_identical(result$params$eligible_family_count, 0L)
})
