# H13b / H13c: zero-reference-sibling family-model cells and the hoisted log values.
#
# The kernel builds one model cell per (marker, sire observation, dam
# observation) when no reference-sibling rows are present, and copies it for every family
# that shares the pattern. The cell is built on first use, so a dosage
# combination no family reaches is never evaluated -- an invalid combination
# the old per-family loop never reached must not start raising. A combination
# a family does reach must raise exactly the old error.

h13b_parents <- function(genotype, sire_ids, dam_ids, family_ids) {
  entries <- lapply(seq_along(family_ids), function(index) {
    list(
      family_id = family_ids[[index]],
      sire_id = sire_ids[[index]],
      dam_id = dam_ids[[index]],
      sire_geno = genotype[sire_ids[[index]], ],
      dam_geno = genotype[dam_ids[[index]], ]
    )
  })
  names(entries) <- family_ids
  class(entries) <- "sibswift_parents"
  entries
}

h13b_zero_ref_sib_genotype <- function() {
  genotype <- rbind(
    S0 = c(0, 0, 1, 2),
    D0 = c(0, 0, 1, 0),
    S2 = c(2, 1, 0, 2),
    D1 = c(1, 1, 2, 0),
    T1 = c(NA_real_, 1, NA_real_, 0),
    T2 = c(0, 2, 1, NA_real_)
  )
  colnames(genotype) <- c("m1", "m2", "m3", "m4")
  genotype
}

test_that("zero-reference-sibling cells are built only for parental combinations in use", {
  genotype <- h13b_zero_ref_sib_genotype()
  cross <- getFromNamespace(".cross_scores_cpp", test_pkg_name())
  error_rate <- c(0, 0.001, 0.002, 0.0005)
  population_af <- c(0, 0.5, 0.25, 0.75)

  # At m1 (af = 0) a sire carrying dosage 2 has zero probability under every
  # state. The only family in the first call uses S0/D0, so the invalid cell is
  # never reached and the call succeeds.
  valid_only <- h13b_parents(genotype, "S0", "D0", "F1")
  expect_no_error(
    cross(
      genotype = genotype[c("S0", "D0", "T1", "T2"), , drop = FALSE],
      parents = valid_only,
      test_ids = c("T1", "T2"),
      error_rate = error_rate,
      population_af = population_af
    )
  )

  # A family that actually reaches the invalid cell raises the original error.
  with_invalid <- h13b_parents(
    genotype, c("S0", "S2"), c("D0", "D0"), c("F1", "F2")
  )
  expect_error(
    cross(
      genotype = genotype[c("S0", "D0", "S2", "T1", "T2"), , drop = FALSE],
      parents = with_invalid,
      test_ids = c("T1", "T2"),
      error_rate = error_rate,
      population_af = population_af
    ),
    "Family evidence has zero probability under the requested error model.",
    fixed = TRUE
  )

  # The error does not depend on where the invalid family sits in the block.
  reversed <- with_invalid[c("F2", "F1")]
  expect_error(
    cross(
      genotype = genotype[c("S0", "D0", "S2", "T1", "T2"), , drop = FALSE],
      parents = reversed,
      test_ids = c("T1", "T2"),
      error_rate = error_rate,
      population_af = population_af
    ),
    "Family evidence has zero probability under the requested error model.",
    fixed = TRUE
  )
})

test_that("zero-reference-sibling cells keep the dosage-encoding errors of the old loop", {
  cross <- getFromNamespace(".cross_scores_cpp", test_pkg_name())
  genotype <- h13b_zero_ref_sib_genotype()
  genotype["S0", "m2"] <- 1.5
  parents <- h13b_parents(genotype, "S0", "D0", "F1")
  expect_error(
    cross(
      genotype = genotype[c("S0", "D0", "T1", "T2"), , drop = FALSE],
      parents = parents,
      test_ids = c("T1", "T2"),
      error_rate = rep(0.001, 4),
      population_af = c(0.5, 0.5, 0.5, 0.5)
    ),
    "Parent genotypes must use dosage encoding 0/1/2/NA.",
    fixed = TRUE
  )

  genotype <- h13b_zero_ref_sib_genotype()
  genotype["D0", "m3"] <- 5
  parents <- h13b_parents(genotype, "S0", "D0", "F1")
  expect_error(
    cross(
      genotype = genotype[c("S0", "D0", "T1", "T2"), , drop = FALSE],
      parents = parents,
      test_ids = c("T1", "T2"),
      error_rate = rep(0.001, 4),
      population_af = c(0.5, 0.5, 0.5, 0.5)
    ),
    "Parent genotypes must use dosage encoding 0/1/2/NA.",
    fixed = TRUE
  )
})

test_that("families that share a parental pattern share the model bitwise", {
  genotype <- h13b_zero_ref_sib_genotype()
  cross <- getFromNamespace(".cross_scores_cpp", test_pkg_name())
  # F1/F3 use S0/D0, F2/F4 use S2/D1; the copies must be identical in every
  # returned matrix.
  parents <- h13b_parents(
    genotype,
    c("S0", "S2", "S0", "S2"),
    c("D0", "D1", "D0", "D1"),
    c("F1", "F2", "F3", "F4")
  )
  scored <- cross(
    genotype = genotype[c("S0", "D0", "S2", "D1", "T1", "T2"), , drop = FALSE],
    parents = parents,
    test_ids = c("T1", "T2"),
    error_rate = c(0.0005, 0.001, 0.002, 0.0015),
    population_af = c(0.15, 0.5, 0.85, 0.4)
  )

  for (field in c(
    "loglik", "log_bf", "effective", "relationship_effective",
    "paternal_half_sib_loglik", "maternal_half_sib_loglik"
  )) {
    expect_identical(
      scored[[field]][, "F1"], scored[[field]][, "F3"],
      info = field
    )
    expect_identical(
      scored[[field]][, "F2"], scored[[field]][, "F4"],
      info = field
    )
  }
})

test_that("zero-reference-sibling cells with missing parents match the R backend", {
  # Every parental combination the kernel can be asked to score is in use on
  # the first two markers -- the pair missing on both sides is dropped upstream
  # as unsupported, the other fifteen are present -- so a cell index that
  # merges two of them (for example the missing observation with dosage 0)
  # cannot hide behind a combination no family reaches. The third marker puts
  # all parents at dosage 0 with a frequency of
  # 0: there the predictive, paternal and maternal offspring distributions
  # coincide, which is the cell that carries `relationship_informative = 0`.
  # Every returned field is compared, including the two the cross-scores
  # wrapper never asks for (`conflict_probability`) and the two that only the
  # joint model exposes.
  genotype <- rbind(
    S0 = c(0, 0, 0),
    S1 = c(1, 1, 0),
    S2 = c(2, 2, 0),
    SN = c(NA_real_, NA_real_, 0),
    D0 = c(0, 0, 0),
    D1 = c(1, 1, 0),
    D2 = c(2, 2, 0),
    DN = c(NA_real_, NA_real_, 0),
    T1 = c(0, 1, 0),
    T2 = c(2, NA_real_, 1)
  )
  colnames(genotype) <- paste0("m", seq_len(ncol(genotype)))
  combination <- expand.grid(
    sire = c("S0", "S1", "S2", "SN"),
    dam = c("D0", "D1", "D2", "DN"),
    stringsAsFactors = FALSE
  )
  parents <- h13b_parents(
    genotype,
    combination$sire,
    combination$dam,
    paste0("F", seq_len(nrow(combination)))
  )
  error_rate <- c(0.001, 0.002, 0.001)
  population_af <- c(0.03, 0.97, 0)

  predictive_r <- getFromNamespace(".predictive_scores_r", test_pkg_name())
  predictive_cpp <- getFromNamespace(".predictive_scores_cpp", test_pkg_name())
  args <- list(
    genotype = genotype,
    parents = parents,
    ref_sibs = NULL,
    test_ids = c("T1", "T2"),
    error_rate = error_rate,
    population_af = population_af,
    ref_sib_contamination = 0.01,
    return_model = TRUE,
    request_conflict_probability = TRUE
  )
  expected <- do.call(predictive_r, args)
  observed <- do.call(predictive_cpp, args)

  for (field in c(
    "log_bf_matrix", "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix", "maternal_half_sib_loglik_matrix"
  )) {
    expect_identical(
      dimnames(observed[[field]]), dimnames(expected[[field]]),
      info = field
    )
    expect_equal(
      observed[[field]], expected[[field]],
      tolerance = 1e-10, info = field
    )
  }
  for (field in c(
    "effective_marker_count", "relationship_effective_marker_count",
    "informative_marker", "relationship_informative_marker"
  )) {
    expect_identical(observed[[field]], expected[[field]], info = field)
  }
  # `record_log_bf` is the parental-record ratio; with HWE priors behind both
  # sides it cancels to rounding level, so what this comparison can catch is a
  # term dropped from the increment (which moves it by tens), not a sum
  # replaced by its last term (both are noise at 1e-15).
  expect_identical(names(observed$record_log_bf), names(expected$record_log_bf))
  expect_equal(
    observed$record_log_bf, expected$record_log_bf, tolerance = 1e-10
  )
  expect_false(is.null(observed$conflict_probability))
  expect_equal(
    observed$conflict_probability, expected$conflict_probability,
    tolerance = 1e-10
  )
  expect_identical(
    observed$joint_model$family_log_state,
    expected$joint_model$family_log_state
  )
  expect_equal(
    observed$joint_model$record_log_bf, expected$joint_model$record_log_bf,
    tolerance = 1e-10
  )
})

test_that("zero-reference-sibling joint model matches the R backend", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 23,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 0,
    n_unknown = 0,
    missing_rate = 0.01,
    seed = 515
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  predictive_r <- getFromNamespace(".predictive_scores_r", test_pkg_name())
  predictive_cpp <- getFromNamespace(".predictive_scores_cpp", test_pkg_name())

  expected <- predictive_r(
    sim$genotype, parents = sim$parents, ref_sibs = NULL,
    test_ids = test_ids, error_rate = 0.001, return_model = TRUE
  )
  observed <- predictive_cpp(
    sim$genotype, parents = sim$parents, ref_sibs = NULL,
    test_ids = test_ids, error_rate = 0.001, return_model = TRUE
  )

  expect_identical(
    dimnames(observed$joint_model$family_log_state),
    dimnames(expected$joint_model$family_log_state)
  )
  expect_equal(
    observed$joint_model$family_log_state,
    expected$joint_model$family_log_state,
    tolerance = 0
  )
  expect_equal(
    observed$log_bf_matrix, expected$log_bf_matrix, tolerance = 1e-10
  )
  expect_identical(
    observed$informative_marker, expected$informative_marker
  )
})
