testthat::skip_on_cran()

.loo_phase1_legacy <- function(observed, ref_sib_weight, family_index,
                               full_log_state, background_obs, cache) {
  n_marker <- length(observed)
  log_state <- full_log_state[family_index, , , , drop = FALSE]
  dim(log_state) <- c(n_marker, 3L, 3L)
  observed_marker <- which(!is.na(observed))
  if (ref_sib_weight > .Machine$double.eps && length(observed_marker) > 0L) {
    for (marker in observed_marker) {
      log_state[marker, , ] <- log_state[marker, , ] -
        ref_sib_weight * cache$ref_sib_log_probability[marker, observed[[marker]] + 1L, , ]
    }
  }
  removed_evidence <- integer(n_marker)
  if (ref_sib_weight > .Machine$double.eps) {
    removed_evidence[observed_marker] <- 1L
  }
  has_evidence <- cache$parent_evidence[family_index, ] |
    cache$ref_sib_evidence_count[family_index, ] - removed_evidence > 0L
  predictive <- matrix(NA_real_, n_marker, 3L)
  for (marker in seq_len(n_marker)) {
    state_probability <- .normalize_log_state(
      log_state[marker, , ],
      family_id = dimnames(full_log_state)[[1L]][[family_index]],
      marker_id = rownames(background_obs)[[marker]]
    )
    child_probability <- vapply(seq_len(3L), function(genotype) {
      sum(state_probability * cache$transmission[, , genotype])
    }, numeric(1))
    predictive[marker, ] <- .child_emission_product( # nolint: object_usage_linter. # In predictive_likelihood.R.
      child_probability, cache$emission[marker, , ]
    )
  }
  informative <- has_evidence & rowSums(
    abs(predictive - background_obs) > 64 * .Machine$double.eps
  ) > 0L
  evidence_marker <- observed_marker[informative[observed_marker]]
  if (length(evidence_marker) == 0L) {
    return(list(log_bf = 0, effective = 0L))
  }
  observed_index <- cbind(evidence_marker, observed[evidence_marker] + 1L)
  list(
    log_bf = sum(
      log(predictive[observed_index]) - log(background_obs[observed_index])
    ),
    effective = length(evidence_marker)
  )
}

.loo_phase1_fixture <- function() {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2, n_snps = 60, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, n_unknown = 0, missing_rate = 0.01,
    error_rate = 0.001, seed = 1616
  ))
  genotype <- sim$genotype
  parent_entries <- .normalize_parents(sim$parents, genotype)
  ref_sibs <- .prepare_ref_sibs(sim$ref_sibs, genotype)
  family_ids <- sort(union(names(parent_entries), unique(ref_sibs$family_id)))
  responsibility <- stats::setNames(rep(1, nrow(ref_sibs)), ref_sibs$individual_id)
  weighted_ref_sibs <- ref_sibs
  weighted_ref_sibs$weight <- weighted_ref_sibs$weight * responsibility[ref_sibs$individual_id]
  population_af <- .reference_background(
    genotype, parent_entries, ref_sibs, NULL
  )$population_af
  error_rate <- .normalize_marker_vector(
    0.01, ncol(genotype), "error_rate", 0, 1, colnames(genotype)
  )
  built <- .ref_sib_loo_full(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    responsibility = responsibility,
    weighted_ref_sibs = weighted_ref_sibs,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    n_cores = 1L,
    static_cache = .static_cache_new()
  )
  list(
    built = built,
    observed = attr(ref_sibs, "geno")[1L, ],
    family_index = match(ref_sibs$family_id[[1L]], family_ids),
    weight = weighted_ref_sibs$weight[[1L]]
  )
}

.loo_phase1_expect_same <- function(observed, weight, family_index, built) {
  arguments <- list(
    observed = observed,
    ref_sib_weight = weight,
    family_index = family_index,
    full_log_state = built$model$family_log_state,
    background_obs = built$model$background_obs,
    cache = built$cache
  )
  expected <- do.call(.loo_phase1_legacy, arguments)
  observed <- do.call(.ref_sib_own_loo_score, arguments)
  testthat::expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE))
  testthat::expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
}

test_that("phase-one LOO matches the scalar implementation for all input shapes", {
  fixture <- .loo_phase1_fixture()
  observed <- fixture$observed
  partial <- observed
  partial[c(1L, 2L, 5L)] <- NA_real_
  cases <- list(
    list(observed = observed, weight = fixture$weight),
    list(observed = partial, weight = fixture$weight),
    list(observed = partial, weight = 0),
    list(observed = partial, weight = 0.5),
    list(observed = partial, weight = 2.5),
    list(observed = rep(NA_real_, length(observed)), weight = fixture$weight)
  )
  for (family_index in seq_len(2L)) {
    for (case in cases) {
      .loo_phase1_expect_same(
        case$observed, case$weight, family_index, fixture$built
      )
    }
  }
})

test_that("phase-one LOO preserves the first non-finite marker error", {
  fixture <- .loo_phase1_fixture()
  broken <- fixture$built$model$family_log_state
  broken[fixture$family_index, 1L, , ] <- -Inf
  arguments <- list(
    observed = fixture$observed,
    ref_sib_weight = fixture$weight,
    family_index = fixture$family_index,
    full_log_state = broken,
    background_obs = fixture$built$model$background_obs,
    cache = fixture$built$cache
  )
  messages <- vapply(list(.loo_phase1_legacy, .ref_sib_own_loo_score), function(fn) {
    tryCatch(
      {
        do.call(fn, arguments)
        ""
      },
      error = function(e) conditionMessage(e)
    )
  }, character(1))
  testthat::expect_identical(messages[[1L]], messages[[2L]])
  testthat::expect_match(messages[[1L]], "zero probability", fixed = TRUE)
})
