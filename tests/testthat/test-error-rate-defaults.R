# ============================================================================
# test-error-rate-defaults.R — unified model default and independent models
#
# The hard-call interpretation entries default to 0.01 when `error_rate` is
# omitted. Simulation generation and `reconstruct_sibships()` keep their own
# independent error models. Explicit rates, including the previous 0.001
# default, are used unchanged; a reference check keeps its frozen rate when
# `assign_families()` omits the argument.
# ============================================================================

.error_default_fixture <- function() {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3, n_snps = 100, n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2, n_unknown = 1, error_rate = 0.01,
    seed = 20261203
  ))
  offspring <- grep("_OFF[0-9]+$", rownames(sim$genotype), value = TRUE)
  unknown <- grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  founders <- grep("^(SIRE|DAM)", rownames(sim$genotype), value = TRUE)
  af <- colMeans(sim$genotype[founders, , drop = FALSE], na.rm = TRUE) / 2
  af[is.nan(af)] <- 0.5
  parent_ids <- c(sim$parents$sire_id, sim$parents$dam_id)
  catalog <- structure(
    data.frame(
      parent_id = parent_ids,
      role = rep(c("SIRE", "DAM"), each = nrow(sim$parents)),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = sim$genotype[parent_ids, , drop = FALSE]
  )
  list(
    sim = sim, test_ids = c(offspring, unknown), offspring = offspring,
    population_af = af, catalog = catalog
  )
}

test_that("unified interpretation entries default to 0.01", {
  ns <- test_pkg_ns()
  public <- c(
    "assign_families", "check_reference_records", "discover_parent_pairs",
    "parentage_log_likelihood", "ref_sib_evidence", "parent_repair_candidates"
  )
  for (fn in public) {
    expect_identical(formals(get(fn, envir = ns))$error_rate, 0.01, info = fn)
  }
  internal <- c(
    ".family_predictive_scores", ".predictive_scores_r",
    ".predictive_scores_cpp", ".prepare_parent_pair_input"
  )
  for (fn in internal) {
    expect_identical(formals(get(fn, envir = ns))$error_rate, 0.01, info = fn)
  }
})

test_that("simulation and reconstruction keep independent error models", {
  ns <- test_pkg_ns()
  expect_identical(formals(get("simulate_sibship_data", envir = ns))$error_rate, 0.001)
  expect_false("error_rate" %in% names(formals(get("reconstruct_sibships", envir = ns))))
  config <- getFromNamespace(".fs_config", test_pkg_name())()
  expect_identical(config$e, 0.01)
  expect_identical(config$delta, 0.001)
})

test_that("omitted and explicit 0.01 agree, and explicit 0.001 is accepted", {
  f <- .error_default_fixture()
  fit_default <- suppressMessages(assign_families(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
    population_af = f$population_af, backend = "R", n_cores = 1L
  ))
  fit_01 <- suppressMessages(assign_families(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
    population_af = f$population_af, error_rate = 0.01,
    backend = "R", n_cores = 1L
  ))
  fit_001 <- suppressMessages(assign_families(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
    population_af = f$population_af, error_rate = 0.001,
    backend = "R", n_cores = 1L
  ))
  expect_true(all(fit_default$params$error_rate == 0.01))
  expect_identical(fit_default$assignment, fit_01$assignment)
  expect_true(all(fit_001$params$error_rate == 0.001))

  check_default <- suppressMessages(check_reference_records(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs,
    population_af = f$population_af, min_effective_markers = 10L,
    n_cores = 1L
  ))
  expect_true(all(check_default$error_rate == 0.01))

  disc_default <- suppressMessages(discover_parent_pairs(
    f$sim$genotype, f$catalog, test_ids = f$offspring[1:3],
    population_af = f$population_af, min_effective_markers = 10L,
    backend = "R", n_cores = 1L
  ))
  disc_01 <- suppressMessages(discover_parent_pairs(
    f$sim$genotype, f$catalog, test_ids = f$offspring[1:3],
    population_af = f$population_af, error_rate = 0.01,
    min_effective_markers = 10L, backend = "R", n_cores = 1L
  ))
  expect_true(all(disc_default$params$error_rate == 0.01))
  expect_identical(disc_default$discovery, disc_01$discovery)

  dams <- f$catalog[f$catalog$role == "DAM", , drop = FALSE]
  attr(dams, "geno") <- f$sim$genotype[dams$parent_id, , drop = FALSE]
  dam_default <- suppressMessages(discover_parent_pairs(
    f$sim$genotype, dams, test_ids = f$offspring[1:3],
    population_af = f$population_af, parent_role = "dam",
    min_effective_markers = 10L, backend = "R", n_cores = 1L
  ))
  dam_01 <- suppressMessages(discover_parent_pairs(
    f$sim$genotype, dams, test_ids = f$offspring[1:3],
    population_af = f$population_af, parent_role = "dam", error_rate = 0.01,
    min_effective_markers = 10L, backend = "R", n_cores = 1L
  ))
  expect_true(all(dam_default$params$error_rate == 0.01))
  expect_identical(dam_default$discovery, dam_01$discovery)

  ll_default <- parentage_log_likelihood(
    f$sim$genotype, f$sim$parents, test_ids = f$offspring[1:2],
    population_af = f$population_af, backend = "R"
  )
  ll_01 <- parentage_log_likelihood(
    f$sim$genotype, f$sim$parents, test_ids = f$offspring[1:2],
    population_af = f$population_af, error_rate = 0.01, backend = "R"
  )
  expect_identical(ll_default, ll_01)

  evidence_default <- suppressMessages(ref_sib_evidence(
    f$sim$genotype, f$sim$ref_sibs, f$sim$parents,
    population_af = f$population_af, min_effective_markers = 10L,
    n_cores = 1L
  ))
  evidence_01 <- suppressMessages(ref_sib_evidence(
    f$sim$genotype, f$sim$ref_sibs, f$sim$parents,
    population_af = f$population_af, error_rate = 0.01,
    min_effective_markers = 10L, n_cores = 1L
  ))
  expect_identical(evidence_default, evidence_01)
})

test_that("a reference check keeps its frozen rate when assignment omits one", {
  f <- .error_default_fixture()
  members <- data.frame(
    individual_id = f$sim$ref_sibs$individual_id,
    family_id = f$sim$ref_sibs$family_id,
    stringsAsFactors = FALSE
  )

  check_001 <- suppressMessages(check_reference_records(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, error_rate = 0.001,
    population_af = f$population_af, min_effective_markers = 10L,
    n_cores = 1L
  ))
  fit_001 <- suppressMessages(assign_families(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
    reference_check = check_001, population_af = f$population_af,
    backend = "R", n_cores = 1L
  ))
  expect_true(all(fit_001$params$error_rate == 0.001))

  check_002 <- suppressMessages(check_reference_records(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, error_rate = 0.02,
    population_af = f$population_af, min_effective_markers = 10L,
    n_cores = 1L
  ))
  fit_002 <- suppressMessages(assign_families(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
    reference_check = check_002, population_af = f$population_af,
    backend = "R", n_cores = 1L
  ))
  expect_true(all(fit_002$params$error_rate == 0.02))

  check_default <- suppressMessages(check_reference_records(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs,
    population_af = f$population_af, min_effective_markers = 10L,
    n_cores = 1L
  ))
  fit_default <- suppressMessages(assign_families(
    f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
    reference_check = check_default, population_af = f$population_af,
    backend = "R", n_cores = 1L
  ))
  expect_true(all(fit_default$params$error_rate == 0.01))

  expect_error(
    suppressMessages(assign_families(
      f$sim$genotype, f$sim$parents, f$sim$ref_sibs, test_ids = f$test_ids,
      reference_check = check_001, population_af = f$population_af,
      error_rate = 0.01, backend = "R", n_cores = 1L
    )),
    "frozen"
  )

  repair_default <- parent_repair_candidates(
    f$sim$genotype, f$sim$parents, members, population_af = f$population_af,
    max_parent_pairs = 10, min_effective_markers = 10L
  )
  repair_01 <- parent_repair_candidates(
    f$sim$genotype, f$sim$parents, members, population_af = f$population_af,
    error_rate = 0.01, max_parent_pairs = 10, min_effective_markers = 10L
  )
  expect_identical(repair_default, repair_01)
})
