test_that("estimate_marker_error recovers defective markers", {
  set.seed(41)
  sim <- simulate_sibship_data(
    n_families = 12,
    n_snps = 150,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    n_unknown_families = 1,
    missing_rate = 0.01,
    error_rate = 0.005,
    seed = 41
  )
  genotype <- sim$genotype
  dirty <- paste0("SNP", 1:8)
  for (marker in dirty) {
    flip <- stats::runif(nrow(genotype)) < 0.2
    genotype[flip, marker] <- sample(0:2, sum(flip), replace = TRUE)
  }

  fit <- estimate_marker_error(genotype, sim$parents, sim$ref_sibs)

  expect_named(
    fit,
    c("marker_error", "global_error", "global_error_upper", "diagnostics")
  )
  expect_identical(names(fit$marker_error), colnames(genotype))
  expect_true(all(fit$marker_error > 0 & fit$marker_error < 0.5))
  expect_gte(fit$global_error_upper, fit$global_error)
  expect_true(all(
    fit$marker_error[!fit$diagnostics$suspect] == fit$global_error_upper
  ))
  clean <- setdiff(colnames(genotype), dirty)
  expect_gt(
    stats::median(fit$marker_error[dirty]),
    3 * stats::median(fit$marker_error[clean])
  )
  diagnostic_rate <- stats::setNames(
    fit$diagnostics$penalized_error_rate,
    fit$diagnostics$marker_id
  )
  expect_gt(
    stats::median(diagnostic_rate[dirty]),
    10 * stats::median(diagnostic_rate[clean])
  )
  flagged <- fit$diagnostics$marker_id[fit$diagnostics$suspect]
  expect_gte(sum(flagged %in% dirty), 6L)
  expect_length(setdiff(flagged, dirty), 0L)
})

test_that("estimate_marker_error output feeds assign_families", {
  sim <- simulate_sibship_data(
    n_families = 5,
    n_snps = 120,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    seed = 43
  )
  fit <- estimate_marker_error(sim$genotype, sim$parents, sim$ref_sibs)
  ref_check <- check_reference_records(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    error_rate = fit$marker_error
  )
  result <- assign_families(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    reference_check = ref_check,
    error_rate = fit$marker_error
  )
  expect_s3_class(result$assignment, "data.frame")
  expect_true(all(is.finite(result$assignment$top1_log_bf)))
})

test_that("clean low-marker panels deploy the conservative pooled bound", {
  sim <- simulate_sibship_data(
    n_families = 40,
    n_snps = 60,
    n_offspring_per_family = 15,
    n_ref_sibs_per_family = 3,
    n_unknown = 60,
    n_unknown_families = 12,
    missing_rate = 0.02,
    error_rate = 0.005,
    seed = 20260901
  )

  fit <- estimate_marker_error(
    sim$genotype,
    sim$parents,
    sim$ref_sibs
  )

  expect_gt(fit$global_error_upper, fit$global_error)
  expect_false(any(fit$diagnostics$suspect))
  expect_identical(
    unique(unname(fit$marker_error)),
    fit$global_error_upper
  )
})

test_that("estimate_marker_error falls back on uninformative markers", {
  sim <- simulate_sibship_data(
    n_families = 4,
    n_snps = 60,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    n_unknown_families = 1,
    seed = 44
  )
  genotype <- sim$genotype
  reference_ids <- unique(c(
    sim$parents$sire_id, sim$parents$dam_id, sim$ref_sibs$individual_id
  ))
  genotype[reference_ids, "SNP1"] <- NA_real_

  fit <- estimate_marker_error(genotype, sim$parents, sim$ref_sibs)

  expect_identical(fit$diagnostics$n_informative[[1L]], 0L)
  expect_identical(
    unname(fit$marker_error[["SNP1"]]),
    fit$global_error_upper
  )
  expect_false(fit$diagnostics$suspect[[1L]])
})

test_that("estimate_marker_error validates its inputs", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 40,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    n_unknown_families = 1,
    seed = 45
  )

  expect_error(
    estimate_marker_error(
      sim$genotype[setdiff(rownames(sim$genotype), "SIRE001"), ],
      sim$parents,
      sim$ref_sibs
    ),
    "absent from"
  )

  bad_ref_sibs <- sim$ref_sibs
  bad_ref_sibs$family_id[[1L]] <- "NOT_A_FAMILY"
  expect_error(
    estimate_marker_error(sim$genotype, sim$parents, bad_ref_sibs),
    "NOT_A_FAMILY"
  )

  expect_error(
    estimate_marker_error(
      sim$genotype,
      sim$parents[, c("family_id", "sire_id")],
      sim$ref_sibs
    ),
    "dam_id"
  )

  single_parent <- sim$parents
  single_parent$sire_id[[1L]] <- NA_character_
  expect_no_error(
    fit <- estimate_marker_error(
      sim$genotype,
      single_parent,
      sim$ref_sibs
    )
  )
  expect_true(all(is.finite(fit$marker_error)))

  fractional <- sim$genotype
  fractional[1L, 1L] <- 0.5
  expect_error(
    estimate_marker_error(fractional, sim$parents, sim$ref_sibs),
    "dosage encoding"
  )

  duplicated_ids <- sim$genotype
  rownames(duplicated_ids)[[2L]] <- rownames(duplicated_ids)[[1L]]
  expect_error(
    estimate_marker_error(duplicated_ids, sim$parents, sim$ref_sibs),
    "unique, non-missing row names"
  )
})

test_that("estimate_marker_error rejects duplicate records", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 40,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    n_unknown_families = 1,
    seed = 46
  )
  duplicate_parent <- rbind(
    sim$parents, sim$parents[1L, , drop = FALSE]
  )
  expect_error(
    estimate_marker_error(
      sim$genotype, duplicate_parent, sim$ref_sibs
    ),
    "duplicate parent rows"
  )

  duplicate_ref <- rbind(
    sim$ref_sibs, sim$ref_sibs[1L, , drop = FALSE]
  )
  expect_error(
    estimate_marker_error(
      sim$genotype, sim$parents, duplicate_ref
    ),
    "duplicate reference-sibling rows"
  )

  factor_parent <- sim$parents
  factor_parent$sire_id <- factor(factor_parent$sire_id)
  expect_error(
    estimate_marker_error(
      sim$genotype, factor_parent, sim$ref_sibs
    ),
    "character"
  )
})

test_that("estimate_marker_error rejects contradictory all-zero AF", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 40,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    n_unknown_families = 1,
    seed = 47
  )
  genotype <- sim$genotype
  genotype["SIRE001", "SNP1"] <- 2
  population_af <- stats::setNames(
    rep(0, ncol(genotype)), colnames(genotype)
  )
  expect_error(
    estimate_marker_error(
      genotype, sim$parents, sim$ref_sibs,
      population_af = population_af
    ),
    "contradicts"
  )
})
