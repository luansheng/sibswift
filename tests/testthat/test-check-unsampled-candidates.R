# ============================================================================
# test-ref_check-unsampled-candidates.R — Single-side unsampled parent candidates
# ============================================================================

.unsampled_case_genotypes <- function(seed = 4, n_marker = 100L) {
  set.seed(seed)
  grand_sire <- rbinom(n_marker, 2, 0.5)
  grand_dam <- rbinom(n_marker, 2, 0.5)
  make_child <- function(sire, dam) {
    rbinom(n_marker, 1, sire / 2) + rbinom(n_marker, 1, dam / 2)
  }
  true_sire <- make_child(grand_sire, grand_dam)
  relative_sire <- make_child(grand_sire, grand_dam)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- rbind(
    REL = relative_sire,
    D = dam,
    A1 = make_child(true_sire, dam),
    A2 = make_child(true_sire, dam)
  )
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  storage.mode(genotype) <- "numeric"
  list(genotype = genotype, true_sire = true_sire)
}

.unsampled_case_ref_sibs <- function() {
  data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
}

.unsampled_case_check <- function(genotype, parents, tau_unsampled_bf) {
  suppressMessages(sibswift_check_references(
    genotype,
    parents,
    .unsampled_case_ref_sibs(),
    population_af = rep(0.5, ncol(genotype)),
    error_rate = 0.05,
    ref_sib_contamination = 0.05,
    min_effective_markers = 20,
    tau_unsampled_bf = tau_unsampled_bf
  ))
}

.unsampled_case_parts <- function(genotype, parents) {
  n_marker <- ncol(genotype)
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sibs <- .prepare_ref_sibs(.unsampled_case_ref_sibs(), genotype)
  spec <- .bundle_state_spec(
    genotype = genotype,
    child_ids = ref_sibs$individual_id,
    child_weight = ref_sibs$weight,
    population_af = rep(0.5, n_marker),
    error_rate = rep(0.05, n_marker),
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L
  )
  control <- list(
    population_af = rep(0.5, n_marker),
    error_rate = rep(0.05, n_marker),
    ref_sib_contamination = 0.05,
    max_parent_pairs = 10000L
  )
  list(
    parent = parent_entries[["F1"]],
    spec = spec,
    control = control,
    sire_pool = .role_parent_pool(parent_entries, "sire"),
    dam_pool = .role_parent_pool(parent_entries, "dam"),
    cache = .bundle_candidate_cache(
      genotype = genotype,
      spec = spec,
      population_af = control$population_af,
      error_rate = control$error_rate,
      ref_sib_contamination = control$ref_sib_contamination
    )
  )
}

.unsampled_case_scored <- function(genotype, parents) {
  parts <- .unsampled_case_parts(genotype, parents)
  .score_parent_candidates(
    genotype = genotype,
    parent = parts$parent,
    spec = parts$spec,
    sire_pool = parts$sire_pool,
    dam_pool = parts$dam_pool,
    control = parts$control
  )
}

test_that("2P families compete against both single-side unsampled candidates", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  scored <- .unsampled_case_scored(case$genotype, parents)

  expect_identical(
    scored$table$candidate_type,
    c("recorded", "unsampled", "half_sib_missing_sire", "half_sib_missing_dam")
  )
  missing_sire <- scored$table[scored$table$candidate_type == "half_sib_missing_sire", ]
  expect_equal(missing_sire$sire_id, NA_character_)
  expect_equal(missing_sire$dam_id, "D")
  expect_equal(missing_sire$pair_key, "HALF_SIB_MISSING_SIRE:?:D")
  missing_dam <- scored$table[scored$table$candidate_type == "half_sib_missing_dam", ]
  expect_equal(missing_dam$sire_id, "REL")
  expect_equal(missing_dam$dam_id, NA_character_)
  expect_equal(missing_dam$pair_key, "HALF_SIB_MISSING_DAM:?:REL")
  expect_length(scored$results, nrow(scored$table))
  expect_true(all(vapply(scored$results, function(result) is.finite(result$loglik), logical(1))))
})

test_that("a recorded parent that is a close relative of the unsampled true parent cannot stay SUPPORTED", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  floored <- .unsampled_case_check(case$genotype, parents, log(10))
  legacy <- .unsampled_case_check(case$genotype, parents, -Inf)

  expect_equal(floored$parents$best_alternative_type, "half_sib_missing_sire")
  expect_gt(floored$parents$recorded_posterior, 0.95)
  expect_gt(floored$parents$bundle_gap_log_bf, log(100))
  expect_lt(floored$parents$unsampled_gap_log_bf, log(10))
  expect_equal(floored$parents$status, "AMBIGUOUS")
  expect_false(floored$families$assignment_ready)
  expect_equal(legacy$parents$status, "SUPPORTED")
})

test_that("a clean recorded trio still clears the single-side unsampled floor", {
  case <- .unsampled_case_genotypes()
  genotype <- rbind(T = case$true_sire, case$genotype[c("D", "A1", "A2"), ])
  parents <- data.frame(
    family_id = "F1", sire_id = "T", dam_id = "D", stringsAsFactors = FALSE
  )
  floored <- .unsampled_case_check(genotype, parents, log(10))
  legacy <- .unsampled_case_check(genotype, parents, -Inf)

  expect_equal(floored$parents$status, "SUPPORTED")
  expect_gt(floored$parents$unsampled_gap_log_bf, log(10))
  expect_equal(legacy$parents$status, "SUPPORTED")
})

test_that("1P families keep the legacy half-sib candidate and bypass the floor", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = NA_character_, dam_id = "D", stringsAsFactors = FALSE
  )
  scored <- .unsampled_case_scored(case$genotype, parents)

  expect_identical(
    scored$table$candidate_type,
    c("recorded", "unsampled", "half_sib_missing_parent")
  )
  expect_equal(scored$table$pair_key[[3L]], "HALF_SIB:?:D")

  floored <- .unsampled_case_check(case$genotype, parents, log(10))
  legacy <- .unsampled_case_check(case$genotype, parents, -Inf)
  expect_equal(floored$parents$candidate_count, 3L)
  expect_true(is.infinite(floored$parents$unsampled_gap_log_bf))
  expect_equal(floored$parents$status, legacy$parents$status)
})

# ---------------------------------------------------------------------------
# CR-A A4: only the recorded row carries the support fields, and the lighter
# return leaves every `loglik` bit for bit as the full computation gives it.
# ---------------------------------------------------------------------------

.cand_raw_double <- function(x) {
  writeBin(as.vector(x), raw(), size = 8L, endian = .Platform$endian)
}

test_that("the recorded candidate keeps its support fields, alternatives keep none", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  parts <- .unsampled_case_parts(case$genotype, parents)
  scored <- .unsampled_case_scored(case$genotype, parents)
  recorded_index <- which(scored$table$candidate_type == "recorded")[[1L]]
  recorded <- scored$results[[recorded_index]]
  # Half-sib candidates take a different build path
  # (`.parent_hs_candidate()`) and do not pass through
  # `.candidate_from_cache()`; this item does not change that. Only rows on
  # this path are checked here.
  cache_rows <- which(scored$table$candidate_type %in% c(
    "recorded", "alternative", "completion", "unsampled"
  ))
  alternative_indices <- setdiff(cache_rows, recorded_index)

  # Recorded candidates: the support fields must be present and have the same
  # shape this function has always produced.
  expect_type(recorded$valid_posterior, "double")
  expect_length(recorded$valid_posterior, ncol(parts$spec$state))
  expect_false(is.na(recorded$effective))
  expect_true(is.finite(recorded$bundle_log_bf))
  expect_identical(recorded$state_count, parts$spec$state_count)
  expect_false(recorded$state_space_exceeded)

  # Other candidates: only the likelihood is guaranteed; post-processing fields
  # are left empty by contract.
  for (index in alternative_indices) {
    result <- scored$results[[index]]
    expect_null(result$valid_posterior)
    expect_true(is.na(result$effective))
    expect_true(is.finite(result$loglik))
    expect_true(is.finite(result$bundle_log_bf))
  }
})

test_that("the lighter return leaves each candidate loglik bitwise unchanged", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  parts <- .unsampled_case_parts(case$genotype, parents)
  scored <- .unsampled_case_scored(case$genotype, parents)
  n_marker <- ncol(case$genotype)
  genotype_of <- function(ids, pool) {
    lapply(ids, function(id) if (.has_id(id)) pool[[id]] else NULL)
  }
  sire_genotypes <- genotype_of(scored$table$sire_id, parts$sire_pool)
  dam_genotypes <- genotype_of(scored$table$dam_id, parts$dam_pool)
  cache_rows <- which(scored$table$candidate_type %in% c(
    "recorded", "alternative", "completion", "unsampled"
  ))

  for (index in cache_rows) {
    full <- .candidate_from_cache(
      cache = parts$cache, spec = parts$spec,
      sire_geno = sire_genotypes[[index]],
      dam_geno = dam_genotypes[[index]]
    )
    lighter <- .candidate_from_cache(
      cache = parts$cache, spec = parts$spec,
      sire_geno = sire_genotypes[[index]],
      dam_geno = dam_genotypes[[index]],
      support = FALSE
    )
    expect_identical(
      .cand_raw_double(full$loglik), .cand_raw_double(lighter$loglik),
      label = sprintf("candidate %d loglik bytes", index)
    )
    expect_identical(
      .cand_raw_double(full$bundle_log_bf), .cand_raw_double(lighter$bundle_log_bf),
      label = sprintf("candidate %d bundle_log_bf bytes", index)
    )
    expect_identical(
      .cand_raw_double(full$loglik), .cand_raw_double(scored$results[[index]]$loglik),
      label = sprintf("candidate %d scored loglik bytes", index)
    )
  }
})

# ---------------------------------------------------------------------------
# CR-A A1: the family-level pre-encoding rebuilds the same indices, and the
# per-candidate results are bitwise those of the per-call encoding.
# ---------------------------------------------------------------------------

test_that("precomputed parent codes match the per-call expression bit for bit", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  parts <- .unsampled_case_parts(case$genotype, parents)
  n_marker <- ncol(case$genotype)
  ids <- c(names(parts$sire_pool), NA_character_, names(parts$sire_pool))
  codes <- .parent_candidate_codes(ids, parts$sire_pool, n_marker)
  expect_length(codes, length(ids))

  for (index in seq_along(ids)) {
    genotype <- if (.has_id(ids[[index]])) {
      parts$sire_pool[[ids[[index]]]]
    } else {
      NULL
    }
    observed <- if (is.null(genotype)) rep(NA_real_, n_marker) else genotype
    expected <- as.integer(observed) + 1L
    expected[is.na(observed)] <- 4L
    expect_identical(codes[[index]], expected, label = sprintf("code %d", index))
  }
})

test_that("the family-level index grid reproduces every scored candidate result", {
  case <- .unsampled_case_genotypes()
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  parts <- .unsampled_case_parts(case$genotype, parents)
  scored <- .unsampled_case_scored(case$genotype, parents)
  genotype_of <- function(ids, pool) {
    lapply(ids, function(id) if (.has_id(id)) pool[[id]] else NULL)
  }
  sire_genotypes <- genotype_of(scored$table$sire_id, parts$sire_pool)
  dam_genotypes <- genotype_of(scored$table$dam_id, parts$dam_pool)
  n_marker <- ncol(case$genotype)
  sire_codes <- .parent_candidate_codes(
    scored$table$sire_id, parts$sire_pool, n_marker
  )
  dam_codes <- .parent_candidate_codes(
    scored$table$dam_id, parts$dam_pool, n_marker
  )
  cache_rows <- which(scored$table$candidate_type %in% c(
    "recorded", "alternative", "completion", "unsampled"
  ))

  for (index in cache_rows) {
    index_vector <- sire_codes[[index]] + 4L * (dam_codes[[index]] - 1L)
    full <- .candidate_from_cache(
      cache = parts$cache, spec = parts$spec,
      sire_geno = sire_genotypes[[index]],
      dam_geno = dam_genotypes[[index]]
    )
    precomputed <- .candidate_from_cache(
      cache = parts$cache, spec = parts$spec,
      sire_geno = NULL, dam_geno = NULL,
      parent_index = index_vector
    )
    expect_identical(precomputed, full, label = sprintf("candidate %d", index))
  }
})
