testthat::skip_on_cran()
# ============================================================================
# test-error-consistency.R — Post-assignment genotyping-error consistency
# (design section 4.2.2)
# ============================================================================

.ec_diagnostic <- getFromNamespace(".error_consistency", test_pkg_name())
.ec_append <- getFromNamespace(".ec_append", test_pkg_name())
.ec_probability <- getFromNamespace(".ec_probability", test_pkg_name())
.ec_budget <- getFromNamespace(".ec_marker_budget", test_pkg_name())
.ec_accumulate <- getFromNamespace(".ec_accumulate", test_pkg_name())
.ec_availability <- getFromNamespace(".ec_availability", test_pkg_name())
.ec_expected_mass <- getFromNamespace(".ec_expected_mass", test_pkg_name())
.ec_marker_blocks <- getFromNamespace(".ec_marker_blocks", test_pkg_name())
.ec_state <- getFromNamespace(".family_marker_state", test_pkg_name())
.ec_predictive <- getFromNamespace(".family_predictive_scores", test_pkg_name())
.ec_observation_copy <- getFromNamespace(".ec_observation_copy", test_pkg_name())
.ec_registered <- getFromNamespace(".ec_registered", test_pkg_name())
.ec_build_candidates <- getFromNamespace(".build_candidate_parents", test_pkg_name())

.ec_run <- function(fixture, mode = "summary", error_rate = 0.01,
                    parents = fixture$parents,
                    conflict_probability = fixture$conflict_probability) {
  .ec_diagnostic(
    assignment = fixture$assignment,
    conflict_matrix = fixture$conflict_matrix,
    effective_count = fixture$effective_count,
    conflict_probability = conflict_probability,
    genotype = fixture$genotype,
    parents = parents,
    error_rate = error_rate,
    reference_family_table = fixture$reference_family_table,
    parent_source = "raw_scoring_parents",
    conflict_matrix_source = "raw",
    mode = mode
  )
}

# A complete-trio fixture: every family carries `n_indiv` offspring, all
# markers are observed everywhere, and the parents are homozygous 0, so the
# diagnostic's own call counts equal `n_marker`. Rates are placed on the
# diagonal (individual x assigned family) and restore to the requested integer
# counts; the expected matrix is constant within a family.
.ec_status_fixture <- function(family_expected, family_conflicts,
                               n_marker = 6L, n_indiv = 2L) {
  n_family <- length(family_expected)
  family_ids <- names(family_expected)
  if (is.null(family_ids)) {
    family_ids <- paste0("F", seq_len(n_family))
  }
  marker_ids <- paste0("M", seq_len(n_marker))
  sire_ids <- paste0("S", seq_len(n_family))
  dam_ids <- paste0("D", seq_len(n_family))
  individual_ids <- unlist(lapply(family_ids, function(family) {
    sprintf("%s_I%d", family, seq_len(n_indiv))
  }), use.names = FALSE)
  genotype <- matrix(
    0L,
    nrow = length(individual_ids) + 2L * n_family,
    ncol = n_marker,
    dimnames = list(c(individual_ids, sire_ids, dam_ids), marker_ids)
  )
  parents <- stats::setNames(lapply(seq_len(n_family), function(index) {
    list(
      family_id = family_ids[[index]],
      sire_id = sire_ids[[index]],
      dam_id = dam_ids[[index]],
      sire_geno = stats::setNames(rep(0L, n_marker), marker_ids),
      dam_geno = stats::setNames(rep(0L, n_marker), marker_ids)
    )
  }), family_ids)
  assignment <- data.frame(
    individual_id = individual_ids,
    assigned_family = rep(family_ids, each = n_indiv),
    status = "ASSIGNED",
    stringsAsFactors = FALSE
  )
  cell_count <- n_indiv * n_marker
  conflict_probability <- matrix(
    rep(family_expected / cell_count, times = n_marker),
    nrow = n_family,
    dimnames = list(family_ids, marker_ids)
  )
  conflict_matrix <- matrix(
    0,
    nrow = length(individual_ids),
    ncol = n_family,
    dimnames = list(individual_ids, family_ids)
  )
  for (index in seq_len(n_family)) {
    rows <- seq.int((index - 1L) * n_indiv + 1L, index * n_indiv)
    total <- family_conflicts[[index]]
    counts <- c(
      rep(total %/% n_indiv + 1L, total %% n_indiv),
      rep(total %/% n_indiv, n_indiv - total %% n_indiv)
    )
    conflict_matrix[rows, index] <- counts / n_marker
  }
  effective_count <- matrix(
    n_marker,
    nrow = length(individual_ids),
    ncol = n_family,
    dimnames = dimnames(conflict_matrix)
  )
  list(
    genotype = genotype,
    parents = parents,
    assignment = assignment,
    conflict_matrix = conflict_matrix,
    effective_count = effective_count,
    conflict_probability = conflict_probability,
    reference_family_table = data.frame(
      family_id = family_ids,
      status = "REGISTERED",
      stringsAsFactors = FALSE
    )
  )
}

# One family, 20 offspring and 100 markers. M2 carries a real Mendelian
# conflict (0 x 0 parents, dosage 2 child); M1 and M2 have zero expectation,
# M3 sits below five expected conflicts, and M4 has exactly five with no
# observed conflict.
.ec_marker_fixture <- function(n_indiv = 20L, n_marker = 100L) {
  marker_ids <- paste0("M", seq_len(n_marker))
  individual_ids <- sprintf("I%02d", seq_len(n_indiv))
  genotype <- matrix(
    0L,
    nrow = n_indiv + 2L,
    ncol = n_marker,
    dimnames = list(c(individual_ids, "S1", "D1"), marker_ids)
  )
  genotype[1L, 2L] <- 2L
  parent_geno <- stats::setNames(rep(0L, n_marker), marker_ids)
  parents <- list(F1 = list(
    family_id = "F1", sire_id = "S1", dam_id = "D1",
    sire_geno = parent_geno, dam_geno = parent_geno
  ))
  assignment <- data.frame(
    individual_id = individual_ids,
    assigned_family = "F1",
    status = "ASSIGNED",
    stringsAsFactors = FALSE
  )
  conflict_matrix <- matrix(
    0,
    nrow = n_indiv,
    ncol = 1L,
    dimnames = list(individual_ids, "F1")
  )
  conflict_matrix[1L, 1L] <- 1 / n_marker
  effective_count <- matrix(
    n_marker,
    nrow = n_indiv,
    ncol = 1L,
    dimnames = dimnames(conflict_matrix)
  )
  expected <- rep(0.005, n_marker)
  expected[1L] <- 0
  expected[2L] <- 0
  expected[3L] <- 0.1
  expected[4L] <- 0.25
  conflict_probability <- matrix(
    expected,
    nrow = 1L,
    dimnames = list("F1", marker_ids)
  )
  list(
    genotype = genotype,
    parents = parents,
    assignment = assignment,
    conflict_matrix = conflict_matrix,
    effective_count = effective_count,
    conflict_probability = conflict_probability,
    reference_family_table = data.frame(
      family_id = "F1",
      status = "REGISTERED",
      stringsAsFactors = FALSE
    )
  )
}

# The denominator fixture: one usable trio, one trio whose offspring row is
# entirely missing, one single-parent family, one family with no parent at all,
# one trio with parent genotypes but none observed, one trio whose parents
# share no observed marker, an X node with a complete trio and an assignment,
# and a rejection.
.ec_denominator_fixture <- function() {
  marker_ids <- paste0("M", seq_len(6L))
  family_ids <- c(
    "F_TRIO", "F_NOCALL", "F_DUO", "F_NOP", "F_NOPG", "F_NOJOINT",
    "F_X", "F_L"
  )
  individual_ids <- c(
    "I_T_OK", "I_T_MISSING", "I_NC", "I_DUO", "I_NOP", "I_NPG",
    "I_NJ", "I_X", "I_REJ"
  )
  parent_rows <- c(
    "S_T", "D_T", "S_NC", "D_NC", "S_DUO", "S_NPG", "D_NPG",
    "S_NJ", "D_NJ", "S_X", "D_X"
  )
  genotype <- matrix(
    0L,
    nrow = length(individual_ids) + length(parent_rows),
    ncol = length(marker_ids),
    dimnames = list(c(individual_ids, parent_rows), marker_ids)
  )
  genotype["I_T_MISSING", ] <- NA_integer_
  genotype["I_NC", ] <- NA_integer_
  genotype["S_NPG", ] <- NA_integer_
  genotype["D_NPG", ] <- NA_integer_
  genotype["S_NJ", seq.int(4L, 6L)] <- NA_integer_
  genotype["D_NJ", seq.int(1L, 3L)] <- NA_integer_
  zero <- stats::setNames(rep(0L, length(marker_ids)), marker_ids)
  missing <- stats::setNames(rep(NA_integer_, length(marker_ids)), marker_ids)
  no_joint_sire <- stats::setNames(
    c(0L, 0L, 0L, NA_integer_, NA_integer_, NA_integer_), marker_ids
  )
  no_joint_dam <- stats::setNames(
    c(NA_integer_, NA_integer_, NA_integer_, 0L, 0L, 0L), marker_ids
  )
  parents <- list(
    F_TRIO = list(
      family_id = "F_TRIO", sire_id = "S_T", dam_id = "D_T",
      sire_geno = zero, dam_geno = zero
    ),
    F_NOCALL = list(
      family_id = "F_NOCALL", sire_id = "S_NC", dam_id = "D_NC",
      sire_geno = zero, dam_geno = zero
    ),
    F_DUO = list(
      family_id = "F_DUO", sire_id = "S_DUO", dam_id = NA_character_,
      sire_geno = zero, dam_geno = NULL
    ),
    F_NOP = list(
      family_id = "F_NOP", sire_id = NA_character_, dam_id = NA_character_,
      sire_geno = NULL, dam_geno = NULL
    ),
    F_NOPG = list(
      family_id = "F_NOPG", sire_id = "S_NPG", dam_id = "D_NPG",
      sire_geno = missing, dam_geno = missing
    ),
    F_NOJOINT = list(
      family_id = "F_NOJOINT", sire_id = "S_NJ", dam_id = "D_NJ",
      sire_geno = no_joint_sire, dam_geno = no_joint_dam
    ),
    F_X = list(
      family_id = "F_X", sire_id = "S_X", dam_id = "D_X",
      sire_geno = zero, dam_geno = zero
    )
  )
  assignment <- data.frame(
    individual_id = individual_ids,
    # A rejected row carries the literal `"REJECT"`, which is also absent from
    # the registered set: the exclusion classes must still count it once.
    assigned_family = c(
      "F_TRIO", "F_TRIO", "F_NOCALL", "F_DUO", "F_NOP", "F_NOPG",
      "F_NOJOINT", "F_X", "REJECT"
    ),
    status = c(rep("ASSIGNED", 8L), "REJECT"),
    stringsAsFactors = FALSE
  )
  conflict_matrix <- matrix(
    0,
    nrow = length(individual_ids),
    ncol = length(family_ids),
    dimnames = list(individual_ids, family_ids)
  )
  effective_count <- matrix(
    0,
    nrow = length(individual_ids),
    ncol = length(family_ids),
    dimnames = dimnames(conflict_matrix)
  )
  effective_count["I_T_OK", "F_TRIO"] <- 6L
  # The X node is scorable and carries two observed conflicts. It stays out of
  # the denominator because the reference table labels it `UNREGISTERED_CROSS`,
  # not because its trio is unusable.
  effective_count["I_X", "F_X"] <- 6L
  conflict_matrix["I_X", "F_X"] <- 2 / 6
  conflict_probability <- matrix(
    0,
    nrow = 6L,
    ncol = length(marker_ids),
    dimnames = list(family_ids[seq_len(6L)], marker_ids)
  )
  conflict_probability["F_TRIO", ] <- 0.5
  list(
    genotype = genotype,
    parents = parents,
    assignment = assignment,
    conflict_matrix = conflict_matrix,
    effective_count = effective_count,
    conflict_probability = conflict_probability,
    reference_family_table = data.frame(
      family_id = family_ids,
      status = c(
        rep("REGISTERED", 6L), "UNREGISTERED_CROSS", "LATENT_PARENT_NODE"
      ),
      stringsAsFactors = FALSE
    )
  )
}

test_that("expected conflicts follow the fitted model, not k times epsilon over two", {
  prior <- getFromNamespace(".hwe_probs", test_pkg_name())(0.5)
  emission <- getFromNamespace(".genotype_emission", test_pkg_name())(0.01)
  transmission <- getFromNamespace(".transmission_array", test_pkg_name())()
  background <- as.numeric(prior %*% emission)
  empty_ref_sibs <- data.frame(
    individual_id = character(0),
    family_id = character(0),
    stringsAsFactors = FALSE
  )
  probability <- function(sire, dam, ref_sibs = empty_ref_sibs,
                          ref_sib_geno = NULL, contamination = 0) {
    entry <- list(
      family_id = "F1", sire_id = "S1", dam_id = "D1",
      sire_geno = sire, dam_geno = dam
    )
    state <- .ec_state(
      entry, "F1", 1L, "M1", prior, emission, transmission,
      ref_sibs, ref_sib_geno, background, contamination
    )
    allowed <- compute_allowed_genotypes(sire, dam)[1L, ]
    sum(state$predictive[!allowed])
  }

  expect_equal(probability(0, 0), 0.0295044677111953, tolerance = 1e-12)
  expect_equal(probability(0, 1), 0.00990049751243781, tolerance = 1e-12)
  expect_equal(probability(1, 1), 0, tolerance = 1e-12)
  # The simplified `k * epsilon / 2` formula would give 0.01 here; the two
  # agree only when the observed parents are treated as error-free truth.
  expect_false(isTRUE(all.equal(
    probability(0, 0), 0.01, tolerance = 1e-12
  )))

  # The constant depends on having no reference-sibling evidence. One dosage-0 reference sibling
  # moves the same 0 x 0 cell to the second value, so the premise is explicit.
  ref_sibs <- data.frame(
    individual_id = "A1",
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  ref_sib_geno <- matrix(
    0,
    nrow = 1L,
    ncol = 1L,
    dimnames = list("A1", "M1")
  )
  expect_equal(
    probability(0, 0, ref_sibs, ref_sib_geno, 0.01),
    0.015056330889018595,
    tolerance = 1e-12
  )
})

test_that("the R and compiled predictive paths agree on conflict probability", {
  testthat::skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "the compiled predictive kernel is not available"
  )
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 40,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 1,
    seed = 11
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  run <- function(backend, request = TRUE) {
    .ec_predictive(
      sim$genotype,
      parents = sim$parents,
      ref_sibs = sim$ref_sibs,
      test_ids = test_ids,
      error_rate = 0.01,
      backend = backend,
      return_model = FALSE,
      request_conflict_probability = request
    )
  }

  r_path <- run("R")
  cpp_path <- run("cpp")
  expect_null(run("R", request = FALSE)$conflict_probability)
  expect_null(run("cpp", request = FALSE)$conflict_probability)
  expect_false(is.null(r_path$conflict_probability))
  expect_false(is.null(cpp_path$conflict_probability))
  expect_equal(
    cpp_path$conflict_probability,
    r_path$conflict_probability,
    tolerance = 1e-12
  )
  expect_identical(
    colnames(r_path$conflict_probability),
    colnames(sim$genotype)
  )
})

test_that("assign_families appends a complete and finite diagnostic", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 80,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    missing_rate = 0.01,
    error_rate = 0.01,
    seed = 301
  ))
  result <- suppressMessages(assign_families(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    error_rate = 0.01,
    backend = "R"
  ))
  diagnostic <- result$error_consistency
  states <- c(
    "NO_CONFLICT", "EXPECTED_ZERO", "WITHIN_ASSUMED",
    "ABOVE_ASSUMED", "INSUFFICIENT"
  )

  expect_identical(
    names(diagnostic),
    c("overall", "by_family", "by_marker", "settings")
  )
  expect_identical(nrow(diagnostic$overall), 1L)
  expect_true(diagnostic$overall$status %in% states)
  expect_true(all(diagnostic$by_family$status %in% states))
  expect_identical(diagnostic$settings$parent_source, "raw_scoring_parents")
  expect_identical(
    diagnostic$settings$conflict_matrix_source, "raw"
  )
  expect_identical(diagnostic$settings$error_consistency_mode, "summary")
  expect_identical(diagnostic$settings$diagnostic_version,
                   "sibswift_error_consistency_v1")
  expect_null(diagnostic$by_marker)
  expect_identical(
    diagnostic$settings$marker_detail$reason, "not_requested"
  )
  excluded <- diagnostic$settings$excluded
  expect_identical(
    sum(unlist(excluded, use.names = FALSE)) +
      diagnostic$overall$n_included,
    nrow(result$assignment)
  )
  numeric_values <- suppressWarnings(as.numeric(
    unlist(diagnostic[c("overall", "by_family")], use.names = FALSE)
  ))
  numeric_values <- numeric_values[!is.na(numeric_values)]
  expect_true(all(is.finite(numeric_values)))
  expect_equal(
    unname(result$params$error_rate),
    rep(0.01, ncol(sim$genotype))
  )
})

test_that("the diagnostic is additive and leaves every existing field alone", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 60,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 1,
    seed = 302
  ))
  run <- function(mode) {
    suppressMessages(assign_families(sim$genotype, sim$parents, sim$ref_sibs, error_rate = 0.01,
                     backend = "R", control = list(error_consistency = mode)))
  }

  none <- strip_native_call_counts(run("none"))
  summary <- strip_native_call_counts(run("summary"))
  expect_false("error_consistency" %in% names(none))
  expect_identical(
    unclass(summary)[setdiff(names(summary), "error_consistency")],
    unclass(none)
  )
  expect_identical(none$params$error_rate, summary$params$error_rate)
})

test_that("marker mode reports its table or the reason it is absent", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 40,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 1,
    seed = 303
  ))
  result <- suppressMessages(assign_families(sim$genotype, sim$parents, sim$ref_sibs, error_rate = 0.01,
                             backend = "R", control = list(error_consistency = "marker")))
  diagnostic <- result$error_consistency
  states <- c(
    "NO_CONFLICT", "EXPECTED_ZERO", "WITHIN_ASSUMED",
    "ABOVE_ASSUMED", "INSUFFICIENT"
  )

  expect_true(is.data.frame(diagnostic$by_marker))
  expect_identical(names(diagnostic$by_marker)[1:2],
                   c("marker_id", "n_families"))
  expect_true(all(diagnostic$by_marker$status %in% states))
  expect_true(diagnostic$settings$marker_detail$computed)
  expect_true(is.na(diagnostic$settings$marker_detail$reason))
  expect_true(.ec_budget(2e6 + 1, 100))
  expect_false(.ec_budget(1000, 100))

  testthat::local_mocked_bindings(
    .ec_marker_budget = function(n_assigned, n_marker) TRUE,
    .package = test_pkg_name()
  )
  fixture <- .ec_status_fixture(rep(1, 5L), rep(0, 5L))
  forced <- .ec_run(fixture, mode = "marker")
  expect_null(forced$by_marker)
  expect_identical(
    forced$settings$marker_detail$reason, "compute_budget"
  )
  expect_false(is.null(forced$overall))
  expect_true(is.data.frame(forced$by_family))
})

test_that("per-marker statuses keep zero expectation out of the small bucket", {
  fixture <- .ec_marker_fixture()
  diagnostic <- .ec_run(fixture, mode = "marker", error_rate = 0.001)
  table <- diagnostic$by_marker

  expect_identical(table$status[[1L]], "NO_CONFLICT")
  expect_identical(table$status[[2L]], "EXPECTED_ZERO")
  expect_identical(
    table$note[[2L]], "conflicts_under_zero_expectation"
  )
  expect_identical(table$status[[3L]], "INSUFFICIENT")
  expect_identical(table$note[[3L]], "expected_conflicts_below_5")
  expect_true(is.na(table$ratio[[3L]]))
  expect_true(is.na(table$ci_low[[3L]]))
  expect_true(is.na(table$ci_high[[3L]]))
  expect_identical(table$status[[4L]], "WITHIN_ASSUMED")
  expect_equal(table$ci_low[[4L]], 0)
  expect_equal(
    table$ci_high[[4L]],
    stats::qgamma(0.975, shape = 1) / 5
  )
})

test_that("only complete trios with a valid call enter the denominator", {
  fixture <- .ec_denominator_fixture()
  diagnostic <- .ec_run(fixture)
  excluded <- diagnostic$settings$excluded

  expect_identical(diagnostic$overall$status, "INSUFFICIENT")
  expect_identical(
    diagnostic$overall$note, "expected_conflicts_below_5"
  )
  expect_identical(diagnostic$overall$n_included, 1L)
  expect_equal(diagnostic$overall$n_calls, 6)
  expect_identical(diagnostic$overall$n_families, 1L)
  expect_identical(diagnostic$overall$n_informative_families, 1L)
  expect_identical(
    diagnostic$by_family$family_id,
    c(
      "F_TRIO", "F_NOCALL", "F_DUO", "F_NOP", "F_NOPG", "F_NOJOINT",
      "F_X"
    )
  )
  expect_identical(
    diagnostic$by_family$note,
    c(
      "expected_conflicts_below_5", "no_informative_marker",
      "no_trio", "no_trio", "no_parent_genotype",
      "no_joint_parent_marker", "no_predictive_model"
    )
  )
  expect_identical(diagnostic$by_family$n_included,
                   c(1L, 0L, 0L, 0L, 0L, 0L, 0L))
  expect_identical(excluded$n_reject, 1L)
  expect_identical(excluded$n_not_registered_family, 1L)
  expect_identical(excluded$n_no_trio_family, 2L)
  expect_identical(excluded$n_no_parent_genotype, 1L)
  expect_identical(excluded$n_no_joint_parent_marker, 1L)
  expect_identical(excluded$n_no_informative_marker, 2L)
  expect_identical(
    sum(unlist(excluded, use.names = FALSE)) +
      diagnostic$overall$n_included,
    nrow(fixture$assignment)
  )
  # `assign_families()` writes `"REJECT"`; a caller-built assignment may leave the
  # family `NA`. Both shapes must give the same exclusive classes.
  reject_na <- fixture
  reject_na$assignment$assigned_family[[9L]] <- NA_character_
  expect_identical(
    .ec_run(reject_na)$settings$excluded,
    excluded
  )
  # The X candidate type has a complete trio and a conflict column, so its
  # observed readings are reported. `status`, not table membership and not the
  # column set, keeps it out of the denominator; the fitted model has no row for
  # it, so the expected side and every derived value stay `NA`.
  x_row <- diagnostic$by_family[diagnostic$by_family$family_id == "F_X", ]
  expect_identical(nrow(x_row), 1L)
  expect_identical(x_row$n_calls, 6)
  expect_identical(x_row$n_conflicts, 2)
  expect_identical(x_row$n_included, 0L)
  expect_true(is.na(x_row$expected_conflicts))
  expect_true(is.na(x_row$ratio))
  expect_true(is.na(x_row$ci_low))
  expect_true(is.na(x_row$ci_high))
  expect_identical(x_row$status, "INSUFFICIENT")
  expect_identical(x_row$note, "no_predictive_model")
  # The overall totals remain registered-only: neither side of the overall
  # ratio picks up the X family's observed conflicts.
  expect_identical(diagnostic$overall$n_conflicts, 0)
  expect_equal(diagnostic$overall$expected_conflicts, 3)
  # The L candidate type has no assigned individual here, so it gets no row.
  expect_false("F_L" %in% diagnostic$by_family$family_id)
})

test_that("an outside scorable family reports readings without a denominator", {
  fixture <- .ec_status_fixture(c(X = 1), c(X = 2), n_indiv = 1L)
  fixture$reference_family_table$status <- "UNREGISTERED_CROSS"
  diagnostic <- .ec_run(fixture)

  # With no registered family the overall row answers "no scoring reference",
  # yet the candidate family's observed side is fully reported.
  expect_identical(diagnostic$overall$status, "INSUFFICIENT")
  expect_identical(diagnostic$overall$note, "no_scoring_reference")
  expect_identical(diagnostic$overall$n_calls, 0)
  expect_identical(diagnostic$overall$n_conflicts, 0)
  expect_identical(diagnostic$by_family$n_calls, 6)
  expect_identical(diagnostic$by_family$n_conflicts, 2)
  expect_true(is.na(diagnostic$by_family$expected_conflicts))
  expect_true(is.na(diagnostic$by_family$ratio))
  expect_identical(diagnostic$by_family$note, "no_predictive_model")
  expect_identical(
    diagnostic$settings$excluded$n_not_registered_family, 1L
  )
})

test_that("overall status follows the design priority order", {
  no_conflict <- .ec_run(.ec_status_fixture(rep(0, 5L), rep(0, 5L)))
  expect_identical(no_conflict$overall$status, "NO_CONFLICT")
  expect_true(is.na(no_conflict$overall$note))

  expected_zero <- .ec_run(.ec_status_fixture(
    rep(0, 5L), c(1L, 0L, 0L, 0L, 0L)
  ))
  expect_identical(expected_zero$overall$status, "EXPECTED_ZERO")
  expect_identical(
    expected_zero$overall$note, "conflicts_under_zero_expectation"
  )

  small <- .ec_run(.ec_status_fixture(
    rep(0.4, 5L), rep(0, 5L)
  ))
  expect_identical(small$overall$status, "INSUFFICIENT")
  expect_identical(small$overall$note, "expected_conflicts_below_5")
  expect_true(is.na(small$overall$ratio))

  no_calls <- .ec_status_fixture(1, 0, n_indiv = 1L)
  no_calls$genotype["F1_I1", ] <- NA_integer_
  no_calls$effective_count["F1_I1", "F1"] <- 0
  no_call_run <- .ec_run(no_calls)
  expect_identical(no_call_run$overall$status, "INSUFFICIENT")
  expect_identical(no_call_run$overall$note, "no_calls")
  expect_identical(
    no_call_run$by_family$note, "no_informative_marker"
  )
})

test_that("the overall sufficiency rules and the all-zero exception are ordered", {
  all_zero <- .ec_run(.ec_status_fixture(rep(1, 5L), rep(0, 5L)))
  expect_identical(all_zero$overall$status, "WITHIN_ASSUMED")
  expect_identical(all_zero$overall$note, "all_zero_observed")
  expect_identical(all_zero$overall$ratio, 0)
  expect_identical(all_zero$overall$ci_low, 0)
  expect_true(is.na(all_zero$overall$ci_high))
  expect_true(is.na(all_zero$overall$ci_method))
  expect_identical(all_zero$overall$n_families, 5L)
  expect_identical(all_zero$overall$n_informative_families, 5L)

  too_few_calls <- .ec_run(.ec_status_fixture(6, 2, n_indiv = 2L))
  expect_identical(too_few_calls$overall$status, "INSUFFICIENT")
  expect_identical(too_few_calls$overall$note, "insufficient_calls")

  # The all-zero exception sits after the two sufficiency checks: an all-zero
  # run short on calls is INSUFFICIENT, not WITHIN_ASSUMED.
  all_zero_few_calls <- .ec_run(.ec_status_fixture(
    rep(1, 5L), rep(0, 5L), n_marker = 4L, n_indiv = 1L
  ))
  expect_identical(all_zero_few_calls$overall$status, "INSUFFICIENT")
  expect_identical(
    all_zero_few_calls$overall$note, "insufficient_calls"
  )

  too_few_families <- .ec_run(.ec_status_fixture(
    c(6, 0, 0, 0, 0), c(2, 0, 0, 0, 0)
  ))
  expect_identical(too_few_families$overall$status, "INSUFFICIENT")
  expect_identical(
    too_few_families$overall$note,
    "insufficient_informative_families"
  )

  all_zero_few_families <- .ec_run(.ec_status_fixture(
    c(6, 0, 0, 0, 0), rep(0, 5L)
  ))
  expect_identical(all_zero_few_families$overall$status, "INSUFFICIENT")
  expect_identical(
    all_zero_few_families$overall$note,
    "insufficient_informative_families"
  )

  degenerate <- .ec_run(.ec_status_fixture(
    rep(1, 5L), rep(2, 5L)
  ))
  expect_identical(degenerate$overall$status, "INSUFFICIENT")
  expect_identical(degenerate$overall$note, "degenerate_jackknife")
  expect_identical(degenerate$overall$ratio, 2)
  expect_true(is.na(degenerate$overall$ci_low))
  expect_true(is.na(degenerate$overall$ci_high))

  design_case <- .ec_run(.ec_status_fixture(
    c(5, 0, 0, 0, 0), c(5, 0, 0, 0, 0)
  ))
  expect_identical(design_case$overall$n_informative_families, 1L)
  expect_identical(design_case$overall$status, "INSUFFICIENT")
  expect_true(is.na(design_case$overall$ci_low))
  expect_true(is.na(design_case$overall$ci_high))
  expect_false(any(is.nan(unlist(design_case$overall))))
})

test_that("the five-conflict sufficiency boundary is decided at exact five", {
  observed <- c(1, 0, 0, 0, 0)
  exact <- .ec_run(.ec_status_fixture(rep(1, 5), observed))
  below <- .ec_run(.ec_status_fixture(
    c(1 - 1e-12, rep(1, 4)), observed
  ))
  above <- .ec_run(.ec_status_fixture(
    c(1 + 1e-12, rep(1, 4)), observed
  ))

  expect_equal(exact$overall$expected_conflicts, 5)
  expect_identical(exact$overall$status, "WITHIN_ASSUMED")

  expect_true(below$overall$expected_conflicts < 5)
  expect_identical(below$overall$status, "INSUFFICIENT")
  expect_identical(
    below$overall$note, "expected_conflicts_below_5"
  )

  expect_true(above$overall$expected_conflicts > 5)
  expect_identical(above$overall$status, "WITHIN_ASSUMED")
})

test_that("the observed-to-expected ratio reports ABOVE and WITHIN", {
  above <- .ec_run(.ec_status_fixture(
    c(0.5, 1, 1.5, 2, 5), c(1, 2, 4, 4, 9)
  ))
  expect_identical(above$overall$status, "ABOVE_ASSUMED")
  expect_equal(above$overall$ratio, 2)
  expect_true(above$overall$ci_low > 1)
  expect_identical(
    above$overall$ci_method, "delete_one_family_sensitivity"
  )

  within <- .ec_run(.ec_status_fixture(
    c(5, 1, 1, 1, 1), c(5, 0, 0, 0, 0)
  ))
  expect_identical(within$overall$status, "WITHIN_ASSUMED")
  expect_true(within$overall$ci_low < 1)
  expect_true(within$overall$ci_high > 1)
})

test_that("zero-expectation families with conflicts enter the leave-one-out set", {
  family_expected <- c(1, 1, 1, 1, 1, 0, 0)
  family_conflicts <- c(0, 1, 0, 1, 0, 5, 0)
  diagnostic <- .ec_run(
    .ec_status_fixture(family_expected, family_conflicts)
  )
  overall <- diagnostic$overall

  expect_identical(overall$n_informative_families, 5L)
  expect_identical(overall$n_conflicts, 7)
  expect_equal(overall$expected_conflicts, 5)
  expect_equal(overall$ratio, 7 / 5)

  # The deletion set is the six families that contribute to either side:
  # families 1-5 carry expected mass, family 6 carries five conflicts with no
  # expected mass. Family 7 contributes nothing and is not deleted.
  total_conflicts <- sum(family_conflicts)
  total_expected <- sum(family_expected)
  deletable <- family_expected > 0 | family_conflicts > 0
  theta_minus <- (total_conflicts - family_conflicts[deletable]) /
    (total_expected - family_expected[deletable])
  expected_mean <- mean(theta_minus)
  se <- sqrt(
    (length(theta_minus) - 1) / length(theta_minus) *
      sum((theta_minus - expected_mean)^2)
  )
  half <- stats::qt(0.975, df = length(theta_minus) - 1) * se
  expect_equal(overall$ci_low, 7 / 5 - half)
  expect_equal(overall$ci_high, 7 / 5 + half)

  # Counterexample: the old deletion set of five positive-expectation
  # families gives a different interval. The check above is therefore
  # sensitive to the sixth family, not just to the formula shape.
  informative <- family_expected > 0
  old_theta <- (total_conflicts - family_conflicts[informative]) /
    (total_expected - family_expected[informative])
  old_mean <- mean(old_theta)
  old_se <- sqrt(
    (length(old_theta) - 1) / length(old_theta) *
      sum((old_theta - old_mean)^2)
  )
  old_half <- stats::qt(0.975, df = length(old_theta) - 1) * old_se
  expect_false(isTRUE(all.equal(half, old_half)))
})

test_that("family intervals use the Poisson working approximation", {
  fixture <- .ec_status_fixture(5, 0, n_indiv = 2L)
  diagnostic <- .ec_run(fixture)
  row <- diagnostic$by_family[1L, ]

  expect_identical(row$n_calls, 12)
  expect_identical(row$n_conflicts, 0)
  expect_equal(row$ci_low, 0)
  expect_equal(row$ci_high, stats::qgamma(0.975, shape = 1) / 5)
  expect_identical(row$ci_method, "poisson_working_approximation")
})

test_that("conflict probability aligns by family and marker ID, not by position", {
  families <- c("A", "B", "C")
  markers <- paste0("M", seq_len(3L))
  probability <- matrix(
    c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
    nrow = 3L,
    dimnames = list(families, markers)
  )
  shuffled <- probability[rev(families), rev(markers), drop = FALSE]
  aligned <- .ec_probability(shuffled, c("A", "B"), c("M1", "M2"))

  expect_identical(dimnames(aligned), list(c("A", "B"), c("M1", "M2")))
  expect_equal(unname(aligned["A", "M1"]), 0.1)
  expect_equal(unname(aligned["B", "M2"]), 0.5)
  expect_error(
    .ec_probability(probability, "D", "M1"),
    "not aligned"
  )
})

test_that("structural misalignment is an error, never a zero", {
  fixture <- .ec_status_fixture(rep(1, 2L), rep(0, 2L))

  unpaired <- fixture
  dimnames(unpaired$effective_count) <- list(
    rev(rownames(fixture$effective_count)),
    colnames(fixture$effective_count)
  )
  expect_error(.ec_run(unpaired), "not paired")

  misaligned <- fixture
  misaligned$conflict_probability <-
    fixture$conflict_probability[-1L, , drop = FALSE]
  expect_error(.ec_run(misaligned), "not aligned")

  miscounted <- fixture
  miscounted$effective_count[1L, 1L] <- 5L
  expect_error(
    .ec_run(miscounted),
    "does not match the trio call counts"
  )
})

test_that("a missing predictive model is reported, not silently zeroed", {
  fixture <- .ec_status_fixture(rep(1, 5L), rep(0, 5L))
  diagnostic <- .ec_run(fixture, mode = "marker",
                        conflict_probability = NULL)
  called <- diagnostic$by_family$n_calls > 0

  expect_identical(diagnostic$overall$status, "INSUFFICIENT")
  expect_identical(
    diagnostic$overall$note, "predictive_model_unavailable"
  )
  expect_true(is.na(diagnostic$overall$ratio))
  expect_true(all(
    diagnostic$by_family$status[called] == "INSUFFICIENT"
  ))
  expect_true(all(
    diagnostic$by_family$note[called] == "predictive_model_unavailable"
  ))
  expect_identical(
    diagnostic$settings$unavailable_reason,
    "predictive_model_unavailable"
  )
  expect_false(any(is.nan(unlist(diagnostic[c("overall", "by_family")]))))
})

test_that("the retained set is not read as a low or high error rate", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 6,
    n_snps = 240,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    error_rate = 0.01,
    seed = 411
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(assign_families(sim$genotype, sim$parents, ref_sibs = sim$ref_sibs, test_ids = test_ids,
                             error_rate = 0.01, backend = "R", control = list(max_conflict = 0)))
  overall <- result$error_consistency$overall

  # `max_conflict = 0` keeps only individuals with zero observed conflicts, so
  # the retained set must never look like an above-assumed signal.
  expect_identical(overall$n_conflicts, 0)
  expect_false(identical(overall$status, "ABOVE_ASSUMED"))
  if (overall$expected_conflicts >= 5 && overall$n_calls >= 30 &&
      overall$n_informative_families >= 5) {
    expect_identical(overall$note, "all_zero_observed")
    expect_identical(overall$ci_low, 0)
    expect_true(is.na(overall$ci_high))
  } else {
    expect_identical(overall$status, "INSUFFICIENT")
  }
})

test_that("a smaller assumed error rate runs without a preset verdict", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 4,
    n_snps = 200,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 1,
    error_rate = 0.01,
    seed = 412
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(assign_families(
    sim$genotype,
    sim$parents,
    ref_sibs = sim$ref_sibs,
    test_ids = test_ids,
    error_rate = 1e-4,
    backend = "R"
  ))
  overall <- result$error_consistency$overall

  expect_true(overall$status %in% c(
    "NO_CONFLICT", "EXPECTED_ZERO", "INSUFFICIENT",
    "WITHIN_ASSUMED", "ABOVE_ASSUMED"
  ))
  numeric_fields <- c(
    "expected_conflicts", "observed_rate", "expected_rate", "excess"
  )
  expect_false(any(is.nan(unlist(overall[numeric_fields]))))
})

test_that("the Static route runs with the diagnostic switched off", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 140,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 0,
    n_unknown = 6,
    n_unknown_families = 2,
    seed = 203
  ))
  test_ids <- c(
    grep("_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  )
  result <- suppressMessages(assign_families(sim$genotype, sim$parents, ref_sibs = NULL, test_ids = test_ids,
                             backend = "R", control = list(min_effective_markers = 20, error_consistency = "none")))
  expect_false("error_consistency" %in% names(unclass(result)))
  expect_true(inherits(result, "sibswift_result"))
})

test_that("the empty-reference path reports no scoring reference", {
  result <- list(
    assignment = data.frame(
      individual_id = "I1",
      assigned_family = NA_character_,
      status = "REJECT",
      stringsAsFactors = FALSE
    ),
    conflict_matrix = matrix(numeric(0), nrow = 1L, ncol = 0L),
    conflict_effective_marker_count =
      matrix(numeric(0), nrow = 1L, ncol = 0L),
    reference_family_table = data.frame(
      family_id = character(0),
      status = character(0),
      stringsAsFactors = FALSE
    )
  )
  genotype <- matrix(
    0L,
    nrow = 2L,
    ncol = 2L,
    dimnames = list(c("I1", "S1"), c("M1", "M2"))
  )
  appended <- .ec_append(
    result, "summary", NULL, NULL, genotype, 0.01
  )
  diagnostic <- appended$error_consistency

  expect_identical(diagnostic$settings$parent_source, "none")
  expect_identical(
    diagnostic$settings$conflict_matrix_source, "empty_reference"
  )
  expect_identical(diagnostic$overall$status, "INSUFFICIENT")
  expect_identical(diagnostic$overall$note, "no_scoring_reference")
})

test_that("a reference-sibling-only reference reports no parent object, not an error", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 80,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    seed = 401
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(assign_families(
    genotype = sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    test_ids = test_ids,
    reference_policy = "none",
    backend = "R"
  ))
  diagnostic <- result$error_consistency

  # Families are registered and the final conflict matrix exists, but there is
  # no parent record to read. The label says so, and every family is a
  # `no_trio` row rather than an internal error.
  expect_identical(diagnostic$settings$parent_source, "none")
  expect_identical(
    diagnostic$settings$conflict_matrix_source, "raw"
  )
  expect_identical(diagnostic$overall$status, "INSUFFICIENT")
  expect_identical(diagnostic$overall$note, "no_calls")
  expect_true(all(diagnostic$by_family$note == "no_trio"))
  expect_identical(
    sum(unlist(diagnostic$settings$excluded, use.names = FALSE)) +
      diagnostic$overall$n_included,
    nrow(result$assignment)
  )
})

test_that("marker blocking bounds the sweep and changes no count", {
  fixture <- .ec_status_fixture(c(3, 2), c(1, 0), n_marker = 40L, n_indiv = 3L)
  ids <- as.character(fixture$assignment$individual_id)
  family_ids <- unique(as.character(fixture$assignment$assigned_family))
  family_index <- match(
    as.character(fixture$assignment$assigned_family), family_ids
  )
  vectors <- .ec_availability(
    fixture$parents, family_ids, colnames(fixture$genotype), fixture$genotype
  )
  full <- .ec_accumulate(
    fixture$genotype, ids, family_ids, family_index, vectors,
    marker_detail = TRUE, cell_budget = 1e9
  )
  chunked <- .ec_accumulate(
    fixture$genotype, ids, family_ids, family_index, vectors,
    marker_detail = TRUE, cell_budget = 4L
  )

  # One marker per block against all markers at once: the totals are integer
  # sums, so they must agree exactly rather than within a tolerance.
  expect_identical(full, chunked)

  # The budget bounds the cells of one block, not the number of markers: at
  # 1,000 individuals a 1e6-cell budget yields 1,000 markers per block, so a
  # 100,000-marker genotype is swept in 100 blocks instead of one 400 MB
  # matrix plus its logical copies.
  blocks <- .ec_marker_blocks(seq_len(100000L), 1000L, cell_budget = 1e6)
  expect_true(all(lengths(blocks) <= 1000L))
  expect_identical(unlist(blocks, use.names = FALSE), seq_len(100000L))
})

test_that("expected-conflict margins are identical under marker blocking", {
  set.seed(31)
  n_family <- 5L
  n_marker <- 29L
  family_ids <- paste0("F", seq_len(n_family))
  marker_ids <- paste0("M", seq_len(n_marker))
  n_fm <- matrix(
    sample(0:6, n_family * n_marker, replace = TRUE),
    nrow = n_family,
    dimnames = list(family_ids, marker_ids)
  )
  probability <- matrix(
    stats::runif(n_family * n_marker),
    nrow = n_family,
    dimnames = list(family_ids, marker_ids)
  )
  full <- .ec_expected_mass(
    probability, family_ids, marker_ids, n_fm,
    marker_detail = TRUE, cell_budget = 1e9
  )
  chunked <- .ec_expected_mass(
    probability, family_ids, marker_ids, n_fm,
    marker_detail = TRUE, cell_budget = 3L
  )

  expect_identical(full$unavailable, chunked$unavailable)
  expect_identical(full$probability, chunked$probability)
  # Floating-point sums over a different block partition may differ in the last
  # bits; the counts above are integers and are checked exactly.
  expect_equal(
    full$expected_family, chunked$expected_family, tolerance = 1e-12
  )
  expect_equal(
    full$expected_marker, chunked$expected_marker, tolerance = 1e-12
  )
})

test_that("the diagnostic is reproducible and records the error-rate shape", {
  fixture <- .ec_status_fixture(rep(1, 5L), rep(2, 5L))
  first <- .ec_run(fixture)
  second <- .ec_run(fixture)

  expect_identical(first, second)
  expect_identical(first$settings$error_rate_mode, "scalar")
  expect_equal(first$settings$error_rate_summary$min, 0.01)
  expect_equal(first$settings$error_rate_summary$median, 0.01)
  expect_equal(first$settings$error_rate_summary$max, 0.01)

  vector_rate <- seq(0.001, 0.006, length.out = ncol(fixture$genotype))
  vector_run <- .ec_run(fixture, error_rate = vector_rate)
  expect_identical(
    vector_run$settings$error_rate_mode, "marker_vector"
  )
  expect_equal(
    vector_run$settings$error_rate_summary$max, max(vector_rate)
  )
})

test_that("an equal-valued marker vector stays a marker vector", {
  fixture <- .ec_status_fixture(rep(1, 5L), rep(2, 5L), n_indiv = 1L)
  constant_vector <- rep(0.01, ncol(fixture$genotype))
  direct <- .ec_run(fixture, error_rate = constant_vector)
  expect_identical(direct$settings$error_rate_mode, "marker_vector")
  expect_identical(.ec_run(fixture)$settings$error_rate_mode, "scalar")

  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 60,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    seed = 907
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(assign_families(
    sim$genotype,
    sim$parents,
    ref_sibs = sim$ref_sibs,
    test_ids = test_ids,
    error_rate = rep(0.01, ncol(sim$genotype))
  ))
  expect_identical(
    result$error_consistency$settings$error_rate_mode, "marker_vector"
  )
})

test_that("a frozen ref_check carries the shape it received into the diagnostic", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 60,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    seed = 908
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  scalar_check <- suppressMessages(check_reference_records(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    error_rate = 0.01,
    min_effective_markers = 10
  ))
  expect_identical(scalar_check$error_rate_mode, "scalar")
  expect_length(scalar_check$error_rate, ncol(sim$genotype))

  scalar_run <- suppressMessages(assign_families(
    sim$genotype, sim$parents, ref_sibs = sim$ref_sibs, test_ids = test_ids,
    reference_check = scalar_check,
    control = list(min_effective_markers = 10)
  ))
  expect_identical(
    scalar_run$error_consistency$settings$error_rate_mode, "scalar"
  )
  expect_identical(
    scalar_run$error_consistency$settings$error_rate_mode_note, NA_character_
  )

  vector_check <- suppressMessages(check_reference_records(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    error_rate = rep(0.01, ncol(sim$genotype)),
    min_effective_markers = 10
  ))
  expect_identical(vector_check$error_rate_mode, "marker_vector")

  legacy_check <- scalar_check
  legacy_check$error_rate_mode <- NULL
  legacy_run <- suppressMessages(assign_families(
    sim$genotype, sim$parents, ref_sibs = sim$ref_sibs, test_ids = test_ids,
    reference_check = legacy_check,
    control = list(min_effective_markers = 10)
  ))
  expect_identical(
    legacy_run$error_consistency$settings$error_rate_mode, "marker_vector"
  )
  expect_identical(
    legacy_run$error_consistency$settings$error_rate_mode_note, "inferred"
  )
})

# ----------------------------------------------------------------------------
# Design 4.2.2: the observation side reads the matrices captured before
# `.slim_node_matrices()`, never the published matrices after slimming.
# ----------------------------------------------------------------------------

.ec_registered_columns <- function() {
  c("F_TRIO", "F_NOCALL", "F_DUO", "F_NOP", "F_NOPG", "F_NOJOINT")
}

# The published result after slimming: the registered family columns survive,
# the X/L candidate columns are gone.
.ec_slim_observation_result <- function(fixture,
                                        columns = .ec_registered_columns()) {
  list(
    assignment = fixture$assignment,
    conflict_matrix = fixture$conflict_matrix[, columns, drop = FALSE],
    conflict_effective_marker_count =
      fixture$effective_count[, columns, drop = FALSE],
    reference_family_table = fixture$reference_family_table
  )
}

.ec_append_with_observation <- function(result, fixture, observation) {
  .ec_append(
    result, "summary", fixture$parents,
    list(conflict_probability = fixture$conflict_probability),
    fixture$genotype, 0.01,
    observation = observation
  )
}

test_that("observed readings come from the pre-slim copy, not the slimmed matrix", {
  fixture <- .ec_denominator_fixture()
  result <- .ec_slim_observation_result(fixture)
  copy <- list(
    conflict_matrix = fixture$conflict_matrix,
    conflict_effective_marker_count = fixture$effective_count
  )
  appended <- .ec_append_with_observation(result, fixture, copy)
  table <- appended$error_consistency$by_family
  x_row <- table[table$family_id == "F_X", ]

  # The out-of-table family's readings survive slimming because they are read
  # from the copy; they stay out of the denominator and the overall totals.
  expect_identical(x_row$n_calls, 6)
  expect_identical(x_row$n_conflicts, 2)
  expect_identical(x_row$n_included, 0L)
  expect_identical(x_row$note, "no_predictive_model")
  expect_identical(appended$error_consistency$overall$n_conflicts, 0)

  # Negative control: with no copy the diagnostic falls back to the published
  # matrix, and the scorable family without a column must abort. Returning
  # zero conflicts here is exactly the defect this check closes.
  expect_error(
    .ec_append_with_observation(result, fixture, NULL),
    "scorable assigned family has no column"
  )
  # The same abort must fire when the post-slim matrices are handed in as the
  # copy, i.e. when the read point is moved after `.slim_node_matrices()`.
  post_slim <- list(
    conflict_matrix = result$conflict_matrix,
    conflict_effective_marker_count = result$conflict_effective_marker_count
  )
  expect_error(
    .ec_append_with_observation(result, fixture, post_slim),
    "scorable assigned family has no column"
  )
})

test_that("registered columns must match between the copy and the published matrix", {
  fixture <- .ec_denominator_fixture()
  result <- .ec_slim_observation_result(fixture)
  copy <- list(
    conflict_matrix = fixture$conflict_matrix,
    conflict_effective_marker_count = fixture$effective_count
  )

  drifted <- copy
  drifted$conflict_matrix["I_T_OK", "F_TRIO"] <- 1
  expect_error(
    .ec_append_with_observation(result, fixture, drifted),
    "Registered family columns differ"
  )

  missing <- copy
  keep <- setdiff(colnames(fixture$effective_count), "F_TRIO")
  missing$conflict_effective_marker_count <-
    fixture$effective_count[, keep, drop = FALSE]
  expect_error(
    .ec_append_with_observation(result, fixture, missing),
    "Registered family columns are missing"
  )
})

test_that("the pre-slim copy is taken only when the diagnostic is enabled", {
  result <- list(
    conflict_matrix = matrix(0, nrow = 1L, ncol = 1L, dimnames = list("I1", "F1")),
    conflict_effective_marker_count =
      matrix(2L, nrow = 1L, ncol = 1L, dimnames = list("I1", "F1"))
  )
  expect_null(.ec_observation_copy(result, enabled = FALSE))

  copy <- .ec_observation_copy(result, enabled = TRUE)
  expect_identical(copy$conflict_matrix, result$conflict_matrix)
  expect_identical(
    copy$conflict_effective_marker_count,
    result$conflict_effective_marker_count
  )
})

test_that("store_full_matrices does not change the diagnostic readings", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 4, n_snps = 200, n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2, n_unknown = 2, seed = 11
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  parent_ids <- unique(c(sim$parents$sire_id, sim$parents$dam_id))
  catalog <- .ec_build_candidates(
    role_table = data.frame(
      sample_id = parent_ids,
      role = ifelse(grepl("^S", parent_ids), "SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = sim$genotype
  )
  run <- function(store_full) {
    suppressMessages(assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
                       ref_sibs, test_ids = test_ids, candidate_parents = catalog, backend = "R",
                     control = list(error_consistency = "marker", store_full_matrices = store_full)))
  }
  full <- run(TRUE)
  slim <- run(FALSE)

  # The two storage settings really differ: the full run keeps the X columns,
  # the default run drops them. Without this the comparison would be vacuous.
  expect_gt(sum(grepl("^VIRTUAL:", colnames(full$conflict_matrix))), 0L)
  expect_identical(
    sum(grepl("^VIRTUAL:", colnames(slim$conflict_matrix))), 0L
  )
  registered <- .ec_registered(full$reference_family_table)
  expect_identical(
    full$conflict_matrix[, registered, drop = FALSE],
    slim$conflict_matrix[, registered, drop = FALSE]
  )

  # Both settings produce the same diagnostic, marker table included.
  expect_identical(slim$error_consistency, full$error_consistency)
  expect_false(is.null(slim$error_consistency$by_marker))
  expect_false(is.null(full$error_consistency$by_marker))
})
