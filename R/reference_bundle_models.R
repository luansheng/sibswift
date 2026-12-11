# ============================================================================
# reference_bundle_models.R — Reference bundle likelihood models
# ============================================================================
#
# Owns family-independent precomputation, candidate caches, shared-parent
# and split-relation likelihoods, cavity calculations and the relationship
# oracle. Parent/sibling record checks, candidate grids, 0P search, freeze
# decisions and the public workflow remain in reference_check.R.

.bundle_state_spec <- function(genotype, child_ids, child_weight,
                                    population_af, error_rate,
                                    ref_sib_mislabel_prior,
                                    max_bundle_states,
                                    enumerate_states = TRUE) {
  n_child <- length(child_ids)
  if (!enumerate_states) {
    state <- matrix(
      TRUE,
      nrow = 1L,
      ncol = n_child,
      dimnames = list(NULL, child_ids)
    )
    background_loglik <- vapply(child_ids, function(child_id) {
      .background_loglik(
        observed = genotype[child_id, ],
        population_af = population_af,
        error_rate = error_rate
      )
    }, numeric(1))
    weighted_background <- child_weight * background_loglik
    return(list(
      exceeded = FALSE,
      state_count = 1L,
      state = state,
      state_log_prior = 0,
      child_ids = child_ids,
      child_weight = child_weight,
      weighted_background = weighted_background,
      background_loglik = sum(weighted_background)
    ))
  }
  if (n_child > floor(log(max_bundle_states, base = 2))) {
    return(list(
      exceeded = TRUE,
      state_count = 2^n_child,
      child_ids = child_ids,
      child_weight = child_weight
    ))
  }

  n_state <- as.integer(2^n_child)
  state_index <- seq.int(0L, n_state - 1L)
  state <- if (n_child == 0L) {
    matrix(logical(0), nrow = 1L, ncol = 0L)
  } else {
    out <- vapply(seq_len(n_child), function(bit) {
      bitwAnd(state_index, bitwShiftL(1L, bit - 1L)) != 0L
    }, logical(n_state))
    matrix(out,
      nrow = n_state, ncol = n_child,
      dimnames = list(NULL, child_ids)
    )
  }
  background_loglik <- vapply(child_ids, function(child_id) {
    .background_loglik(
      observed = genotype[child_id, ],
      population_af = population_af,
      error_rate = error_rate
    )
  }, numeric(1))
  weighted_background <- child_weight * background_loglik
  state_log_prior <- if (n_child == 0L) {
    0
  } else {
    rowSums(ifelse(
      state,
      log1p(-ref_sib_mislabel_prior),
      log(ref_sib_mislabel_prior)
    ))
  }

  list(
    exceeded = FALSE,
    state_count = n_state,
    state = state,
    state_log_prior = state_log_prior,
    child_ids = child_ids,
    child_weight = child_weight,
    weighted_background = weighted_background,
    background_loglik = sum(weighted_background)
  )
}

.bundle_marginal <- function(spec, likelihood) {
  if (isTRUE(spec$exceeded)) {
    return(list(
      loglik = NA_real_,
      effective = 0L,
      valid_posterior = rep(NA_real_, length(spec$child_ids)),
      state_count = spec$state_count,
      state_space_exceeded = TRUE
    ))
  }

  n_state <- nrow(spec$state)
  state_loglik <- rep(-Inf, n_state)
  state_effective <- integer(n_state)
  for (index in seq_len(n_state)) {
    valid <- which(spec$state[index, ])
    fit <- likelihood(valid)
    invalid <- setdiff(seq_along(spec$child_ids), valid)
    state_loglik[[index]] <- fit$loglik + sum(spec$weighted_background[invalid])
    state_effective[[index]] <- fit$effective
  }

  log_weight <- state_loglik + spec$state_log_prior
  marginal <- .log_sum_exp_values(log_weight)
  posterior <- numeric(length(log_weight))
  finite <- is.finite(log_weight)
  if (any(finite)) {
    posterior[finite] <- exp(log_weight[finite] - marginal)
  }
  valid_posterior <- if (ncol(spec$state) == 0L) {
    numeric(0)
  } else {
    colSums(spec$state * posterior)
  }
  all_valid <- if (ncol(spec$state) == 0L) {
    1L
  } else {
    which(rowSums(spec$state) == ncol(spec$state))[[1L]]
  }

  list(
    loglik = marginal,
    effective = state_effective[[all_valid]],
    valid_posterior = valid_posterior,
    state_count = spec$state_count,
    state_space_exceeded = FALSE
  )
}

.bundle_candidate_loglik <- function(genotype, spec, sire_geno,
                                          dam_geno, population_af,
                                          error_rate,
                                          ref_sib_contamination,
                                          static = NULL) {
  out <- .bundle_marginal(spec, function(valid) {
    .shared_offspring_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[valid],
      child_weight = spec$child_weight[valid],
      sire_geno = sire_geno,
      dam_geno = dam_geno,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
  })
  out$background_loglik <- if (isTRUE(spec$exceeded)) {
    NA_real_
  } else {
    spec$background_loglik
  }
  out$bundle_log_bf <- out$loglik - out$background_loglik
  out
}

# The **family-independent** layer of the candidate cache (W5 profiling
# candidate 1).
#
# The outer loop of `.bundle_candidate_cache()` runs over markers ×
# parent-observation combinations and depends only on `genotype` /
# `population_af` / `error_rate`, **not on `spec` (the family)**; but it lives
# inside the cache function, so every family recomputes it — F families means
# F passes. W5 profiling measured this function at 55.6 % of total
# `assign_families()` time, and most of that is exactly this repeated
# family-independent part.
#
# The extraction moves only **where** the computation happens; it does not
# change the inputs, association order, or call sequence of any floating-point
# operation: `parent_log_state` / `offspring_probability` / `background_obs`
# are computed per marker in advance and then read back. Parent normalizers are
# evaluated only for parent-index states requested by downstream candidates;
# their values are the same doubles as the self-built path, pinned by
# `benchmarks/test_bundle_cache_precompute_equivalence.R`.
#
# `prior` / `emission` (W5 profiling candidate 5) were already computed inside
# the loop but were not returned, so `.shared_parent_loglik()` recomputed
# the same pair per marker on the other half of the call chain. This only
# returns them as well; values still come from the same `.hwe_probs()` /
# `.genotype_emission()` and the same `population_af` / `error_rate`.
#
# Memory cost: n_marker × 16 4×4 state matrices (about 2.3 MB for 1,129
# markers), plus the new `prior` (3 doubles per marker) and `emission` (3×3 per
# marker), about 108 KB for 1,129 markers, negligible in the reference check's total
# footprint.
#
# @return list, for `.bundle_candidate_cache(precompute = )` and
#   `.shared_parent_loglik(precompute = )`.
.bundle_precompute <- function(genotype, population_af, error_rate,
                                    parent_index_usage = NULL) {
  observed_values <- c(0, 1, 2, NA_real_)
  parent_observation <- expand.grid(
    sire = observed_values,
    dam = observed_values,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  n_marker <- ncol(genotype)
  n_parent_observation <- nrow(parent_observation)
  marker_id <- colnames(genotype)
  if (is.null(parent_index_usage)) {
    parent_index_usage <- matrix(
      TRUE,
      nrow = n_marker,
      ncol = n_parent_observation
    )
  }
  stopifnot(identical(
    dim(parent_index_usage),
    c(n_marker, n_parent_observation)
  ))
  # `parent_informative` only looks at whether the parent observation is
  # missing; it is independent of marker and state.
  parent_informative <- !is.na(parent_observation$sire) |
    !is.na(parent_observation$dam)
  transmission <- .transmission_array()

  background_obs <- vector("list", n_marker)
  offspring_probability <- vector("list", n_marker)
  parent_log_state <- vector("list", n_marker)
  prior_by_marker <- vector("list", n_marker)
  emission_by_marker <- vector("list", n_marker)
  parent_normalizer <- matrix(
    NA_real_,
    nrow = n_marker,
    ncol = n_parent_observation
  )

  for (marker in seq_len(n_marker)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    prior_by_marker[[marker]] <- prior
    emission_by_marker[[marker]] <- emission
    background_obs[[marker]] <- as.numeric(prior %*% emission)
    offspring_probability[[marker]] <- lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
    states <- vector("list", n_parent_observation)
    for (parent_index in seq_len(n_parent_observation)) {
      sire_observed <- parent_observation$sire[[parent_index]]
      dam_observed <- parent_observation$dam[[parent_index]]
      state <- outer(log(prior), log(prior), "+")
      if (!is.na(sire_observed)) {
        state <- sweep(
          state,
          1L,
          log(emission[, sire_observed + 1L]),
          "+"
        )
      }
      if (!is.na(dam_observed)) {
        state <- sweep(
          state,
          2L,
          log(emission[, dam_observed + 1L]),
          "+"
        )
      }
      states[[parent_index]] <- state
      if (parent_index_usage[marker, parent_index]) {
        parent_normalizer[marker, parent_index] <- .log_sum_exp(
          state,
          family_id = "BUNDLE_CACHE",
          marker_id = marker_id[[marker]]
        )
      }
    }
    parent_log_state[[marker]] <- states
  }

  list(
    parent_observation = parent_observation,
    parent_informative = parent_informative,
    n_marker = n_marker,
    n_parent_observation = n_parent_observation,
    marker_id = marker_id,
    background_obs = background_obs,
    offspring_probability = offspring_probability,
    prior = prior_by_marker,
    emission = emission_by_marker,
    parent_log_state = parent_log_state,
    parent_normalizer = parent_normalizer,
    # The transmission model is carried out with this precomputation too: the
    # per-marker log tables below are determined jointly by it, `emission`, and
    # `background_obs`, so keeping them in one return value closes the
    # dependency structure by construction.
    transmission = transmission
  )
}

.bundle_precompute_usage <- function(precompute, parent_index_usage) {
  stopifnot(identical(
    dim(parent_index_usage),
    dim(precompute$parent_normalizer)
  ))
  needed <- parent_index_usage & is.na(precompute$parent_normalizer)
  for (marker in which(rowSums(needed) > 0L)) {
    for (parent_index in which(needed[marker, ])) {
      precompute$parent_normalizer[marker, parent_index] <- .log_sum_exp(
        precompute$parent_log_state[[marker]][[parent_index]],
        family_id = "BUNDLE_CACHE",
        marker_id = precompute$marker_id[[marker]]
      )
    }
  }
  precompute
}

.parent_pair_usage_r <- function(sire_genotypes, dam_genotypes, n_marker,
                                      include_missing = FALSE,
                                      sire_codes = NULL, dam_codes = NULL) {
  usage <- matrix(FALSE, nrow = n_marker, ncol = 16L)
  markers <- seq_len(n_marker)
  for (index in seq_along(sire_genotypes)) {
    parent_index <- if (is.null(sire_codes)) {
      .parent_index_pair(
        sire_genotypes[[index]],
        dam_genotypes[[index]],
        n_marker
      )
    } else {
      sire_codes[[index]] + 4L * (dam_codes[[index]] - 1L)
    }
    usage[cbind(markers, parent_index)] <- TRUE
  }
  if (include_missing) {
    missing_index <- .parent_index_pair(NULL, NULL, n_marker)
    usage[cbind(markers, missing_index)] <- TRUE
  }
  usage
}

.parent_pair_usage <- function(sire_genotypes, dam_genotypes, n_marker,
                                    include_missing = FALSE,
                                    sire_codes = NULL, dam_codes = NULL) {
  stopifnot(is.null(sire_codes) == is.null(dam_codes))
  if (!is.null(sire_codes)) {
    stopifnot(
      length(sire_codes) == length(sire_genotypes),
      length(dam_codes) == length(dam_genotypes)
    )
  }
  if (is.null(sire_codes) || is.null(.cand_kernel_admit())) {
    return(.parent_pair_usage_r(
      sire_genotypes = sire_genotypes,
      dam_genotypes = dam_genotypes,
      n_marker = n_marker,
      include_missing = include_missing,
      sire_codes = sire_codes,
      dam_codes = dam_codes
    ))
  }
  if (!is.loaded("parent_pair_usage_cpp", PACKAGE = .pkg_name())) {
    .native_cpp_abort(
      "candidate scoring", "parent_pair_usage_cpp",
      reason = "the `parent_pair_usage_cpp` symbol is not loaded",
      pure_r = "`options(sibswift.candidate_kernel = \"R\")`"
    )
  }
  .Call(
    "parent_pair_usage_cpp",
    sire_codes,
    dam_codes,
    as.integer(n_marker),
    include_missing,
    PACKAGE = .pkg_name()
  )
}

# Wrap one batch's family-independent precomputation as a closure that is
# built once and reused thereafter.
#
# A closure rather than building it directly before the `lapply` keeps the
# evaluation timing identical to the original: the original computed these
# only for families that actually reached `.bundle_candidate_cache()`,
# and a family can **return early** because `known_parent_n == 0`, because
# reference-sibling information is insufficient, or because the state space is too large.
# Building unconditionally at the start of a batch would make those families do
# work they never did — and would also trigger errors early that previously
# never fired.
.precompute_thunk <- function(genotype, population_af, error_rate) {
  cached <- NULL
  function(parent_index_usage = NULL) {
    if (is.null(parent_index_usage)) {
      parent_index_usage <- matrix(FALSE, nrow = ncol(genotype), ncol = 16L)
    }
    if (is.null(cached)) {
      cached <<- .bundle_precompute(
        genotype = genotype,
        population_af = population_af,
        error_rate = error_rate,
        parent_index_usage = parent_index_usage
      )
    } else {
      cached <<- .bundle_precompute_usage(cached, parent_index_usage)
    }
    cached
  }
}

# H4: the per-marker static layer for sibling-bundle checks. It differs from
# `.bundle_precompute()` in two ways: first, it builds **only the parent
# state in which both parent observations are missing** (sibling-bundle checks
# carry no parent genotypes, so no consumer reads the other 15 combinations);
# second, it builds **lazily per marker**, evaluating only when that marker is
# first actually read, and reused for the whole ref_check thereafter.
#
# The compact layout keeps 3,176 bytes per marker entry. Six retained numeric
# fields hold 1,968 bytes: parent 4x4 log state 344, its normalising constant 56,
# offspring log table 1,112, sire path log table 320, single-parent log state 80,
# and its normalising constant 56. The remaining 1,208 bytes are the list's own
# slots, names, and attributes. The four build-only fields (`prior`, `emission`,
# `background_obs`, and `offspring_probability`) stay NULL and are recomputed
# only on parent-observation or dam paths that still consume them. The layer therefore needs about
# 31 MiB for 10,209 markers and 167 MiB for 55,000 markers, **built once per
# process** (summed across processes when parallel). It has no 16
# parent-observation combinations, but it carries two extra log tables for the
# offspring and the sire.
#
# Why not call `.bundle_precompute()` directly: that constructor
# unconditionally builds all 16 parent-observation combinations. The public
# entry's counterexample (0P reference siblings, two markers, frequencies (0, 0.5), error
# rates (0, 0.001)) previously succeeded, and building unused combinations in
# advance raises an error at a zero probability. Building lazily per marker
# also preserves two original paths: "an all-missing marker does not take part"
# and "return early when the state space is too large" — a family that returns
# early never calls the returned accessor at all.
#
# Only family-independent quantities: prior, emission matrix, background
# observation probability, offspring probabilities for the three observation
# dosages and two log tables, the 4x4 log state and its normalising constant
# when parents are all missing, and the one log table computed along the sire
# path under the shared-single-parent model. Offspring grouping, weights,
# state normalisation, and per-group reduction are not here.
#
# The formal parameters are metadata only; no genotype matrix is accepted.
# The accessor's **enclosing environment is this function's evaluation frame**,
# and every binding in that frame is serialised with the accessor; once a
# matrix were bound there, each PSOCK worker would receive an extra serialised
# copy of the whole matrix (R's serialiser does not deduplicate ordinary atomic
# vectors, and the caller's own `one_family` closure already carries one).
# A 1,000 × 55,000 double matrix is about 420 MiB, enough on top of the
# per-marker static layer to exhaust memory in a large ref_check. The caller's
# `one_family` still uses `genotype` directly; only the copy retained in the
# accessor's environment is removed here.
.sibling_static_thunk <- function(n_marker, marker_id, population_af,
                                       error_rate, ref_sib_contamination) {
  # Both closures receive explicit environments below so that no formal promise
  # can retain the reference check frame or its genotype matrix during serialization.
  transmission <- .transmission_array()
  entries <- vector("list", n_marker)
  build <- function(marker) {
    # Evaluation order matches the original loop in
    # `.shared_offspring_loglik()`: prior, emission, background, parent
    # state, normalising constant, and only then offspring observation
    # probabilities and log tables.
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    background_obs <- as.numeric(prior %*% emission)
    parent_log_state <- outer(log(prior), log(prior), "+")
    parent_normalizer <- .log_sum_exp(
      parent_log_state,
      family_id = "BUNDLE",
      marker_id = marker_id[[marker]]
    )
    offspring_probability <- lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
    full_emission_log <- .offspring_emission_log(
      transmission,
      emission,
      background_obs,
      ref_sib_contamination,
      0:2,
      offspring_probability = offspring_probability
    )
    # The shared-single-parent model's two computation paths are not merged:
    # this builds only the sire table that sibling-bundle checks actually
    # consume; the dam path is still evaluated with `crossprod()` at the call
    # site (see `.shared_parent_emit_log()`).
    sire_emission_log <- .shared_parent_emit_log(
      transmission,
      emission,
      prior,
      background_obs,
      ref_sib_contamination,
      "sire",
      0:2,
      offspring_probability = offspring_probability
    )
    shared_parent_log_state <- log(prior)
    list(
      prior = NULL,
      emission = NULL,
      background_obs = NULL,
      parent_log_state = parent_log_state,
      parent_normalizer = parent_normalizer,
      offspring_probability = NULL,
      full_emission_log = full_emission_log,
      sire_emission_log = sire_emission_log,
      shared_parent_log_state = shared_parent_log_state,
      shared_parent_normalizer = .log_sum_exp_values(shared_parent_log_state)
    )
  }
  accessor <- function(marker) {
    entry <- entries[[marker]]
    if (is.null(entry)) {
      entry <- build(marker)
      entries[[marker]] <<- entry
    }
    entry
  }
  build <- utils::removeSource(build)
  accessor <- utils::removeSource(accessor)
  environment(build) <- list2env(
    list(
      population_af = population_af,
      error_rate = error_rate,
      marker_id = marker_id,
      ref_sib_contamination = ref_sib_contamination,
      transmission = transmission
    ),
    parent = .pkg_ns()
  )
  environment(accessor) <- list2env(
    list(entries = entries, build = build),
    parent = .pkg_ns()
  )
  # Callers use this attribute to check that "this static layer and the
  # genotype in hand are the same input"; each of the two accessor entry
  # points checks it once. When wrapping this accessor, carry the attribute
  # along, or the entry points reject it as "not the one this constructor
  # produced".
  attr(accessor, "n_marker") <- n_marker
  accessor
}

.bundle_candidate_cache <- function(genotype, spec, population_af,
                                         error_rate, ref_sib_contamination,
                                         precompute = NULL,
                                         parent_index_usage = NULL) {
  n_marker <- ncol(genotype)
  if (is.null(parent_index_usage)) {
    parent_index_usage <- matrix(TRUE, nrow = n_marker, ncol = 16L)
  }
  stopifnot(identical(dim(parent_index_usage), c(n_marker, 16L)))
  child_genotype <- genotype[spec$child_ids, , drop = FALSE]
  n_state <- nrow(spec$state)
  state_valid <- lapply(seq_len(n_state), function(state_index) {
    which(spec$state[state_index, ])
  })
  active_children <- which(colSums(spec$state) > 0L)
  marker_active <- if (length(active_children) == 0L) {
    rep(FALSE, n_marker)
  } else {
    colSums(!is.na(child_genotype[active_children, , drop = FALSE])) > 0L
  }
  parent_index_usage <- parent_index_usage & marker_active
  # `precompute` has three states: NULL = build in place (backward compatible,
  # and the control path for the equivalence regression); list = use directly;
  # function = read on demand (see `.precompute_thunk()`).
  if (is.function(precompute)) {
    precompute <- precompute(parent_index_usage)
  }
  if (is.null(precompute)) {
    precompute <- .bundle_precompute(
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate,
      parent_index_usage = parent_index_usage
    )
  }
  precompute <- .bundle_precompute_usage(precompute, parent_index_usage)
  parent_informative <- precompute$parent_informative
  contribution <- array(
    0,
    dim = c(n_marker, precompute$n_parent_observation, n_state)
  )
  effective <- array(FALSE, dim = dim(contribution))

  for (marker in seq_len(n_marker)) {
    background_obs <- precompute$background_obs[[marker]]
    offspring_probability <- precompute$offspring_probability[[marker]]
    marker_id <- precompute$marker_id[[marker]]
    marker_states <- precompute$parent_log_state[[marker]]
    marker_observed_child <- lapply(state_valid, function(valid) {
      valid[!is.na(child_genotype[valid, marker])]
    })
    # `log((1 - c) * family_probability + c * background_probability)` depends
    # only on (marker, offspring observation dosage): not on parent_index,
    # state_index, or offspring identity, yet the original recomputed it in the
    # innermost of the marker × 16 parent observations × state × offspring
    # four-level loop. This computes the dosages that actually occur for the
    # marker first (only those used), and the inner loop reads them by original
    # position; weight multiplication and per-offspring accumulation stay in
    # place and in order, so `contribution` / `effective` are bitwise
    # unchanged.
    #
    # The `offspring_probability` passed in, together with `emission` /
    # `background_obs` / `transmission`, all come from the same `precompute`
    # (same ordered marker axis, same `population_af`, same `error_rate`), and
    # `ref_sib_contamination` comes from this call — the five dependencies
    # close by construction, so no stale table is carried across calls.
    observed_dosages <- child_genotype[, marker]
    observed_dosages <- observed_dosages[!is.na(observed_dosages)]
    # The table is built from the non-missing dosages that actually occur for
    # the marker, with no further selection: every value in `observed_child`
    # comes from the same column, so every value the inner loop can index is
    # already in the table; an illegal value (such as 3) goes out of bounds at
    # `offspring_probability[[observed + 1L]]` while the table is built — the
    # same failure point, the same condition class, and the same message as the
    # line before the change.
    emission_log <- .offspring_emission_log(
      precompute$transmission,
      precompute$emission[[marker]],
      background_obs,
      ref_sib_contamination,
      observed_dosages,
      offspring_probability = offspring_probability
    )
    # `child_weight[[child]] * emission_log[[observed + 1L]]` depends only on
    # (marker, child), not on parent_index or state_index; the original
    # recomputed it in the innermost of the marker × parent observation ×
    # state × offspring four-level loop. This computes each offspring's product
    # per marker first and the inner loop reads it by original position; both
    # operands of the addition and their order are unchanged, so
    # `contribution` / `effective` are bitwise unchanged.
    weighted_emission <- lapply(seq_len(nrow(child_genotype)), function(child) {
      observed <- child_genotype[child, marker]
      if (is.na(observed)) {
        return(NULL)
      }
      spec$child_weight[[child]] * emission_log[[observed + 1L]]
    })
    for (parent_index in which(parent_index_usage[marker, ])) {
      parent_log_state <- marker_states[[parent_index]]
      parent_normalizer <- precompute$parent_normalizer[marker, parent_index]
      parent_informative_this <- parent_informative[[parent_index]]
      for (state_index in seq_len(n_state)) {
        observed_child <- marker_observed_child[[state_index]]
        if (length(observed_child) == 0L) {
          next
        }
        joint_log_state <- parent_log_state
        for (child in observed_child) {
          joint_log_state <- joint_log_state + weighted_emission[[child]]
        }
        joint_normalizer <- .log_sum_exp(
          joint_log_state,
          family_id = "BUNDLE_CACHE",
          marker_id = marker_id
        )
        contribution[marker, parent_index, state_index] <-
          joint_normalizer - parent_normalizer
        effective[marker, parent_index, state_index] <-
          parent_informative_this || length(observed_child) >= 2L
      }
    }
  }
  list(contribution = contribution, effective = effective)
}

# `ifelse()` scans `test` and `!test` separately and evaluates all of `yes`
# and `no`, which is the largest pure overhead on this hot path when the marker
# count is large. Rewritten as "encode the whole vector, then overwrite the
# missing positions"; the integer result is bitwise identical:
# `as.integer(NA_real_) + 1L` yields NA, which `4L` then overwrites, and the
# type is still integer. The only difference is `length(x) == 0`: `ifelse`
# returns `logical(0)`, this returns `integer(0)`. That difference stays in a
# local variable and never escapes —
# `parent_index <- sire_code + 4L * (dam_code - 1L)` is `integer(0)` either
# way, so `gather_index` and everything downstream are identical. This is
# measured, not inferred: calling this function directly on a constructed
# 0-marker cache gives `identical()` TRUE.
#
# The encoding depends only on the parent individual's genotype vector, not on
# whom it is paired with or which candidate is scored. Within a family, the
# same pool individual appears repeatedly across hundreds to thousands of
# candidate pairs, so `.score_parent_candidates()` encodes each individual
# once (`.parent_candidate_codes()`), and each scoring pass only does the
# final combination.
.encode_parent_code <- function(genotype, n_marker) {
  observed <- if (is.null(genotype)) rep(NA_real_, n_marker) else genotype
  code <- as.integer(observed) + 1L
  code[is.na(observed)] <- 4L
  code
}

# Replace the parent IDs on both sides of each candidate-table row with lists
# of encoded genotype vectors. `unique()` preserves order and `match()` treats
# NA as an ordinary value in matching; neither consumes random numbers. The
# encoding corresponds item by item to the criterion
# `.parent_candidates()` used to take genotypes (`.has_id()`).
.parent_candidate_codes <- function(ids, pool, n_marker) {
  unique_ids <- unique(ids)
  codes <- lapply(unique_ids, function(parent_id) {
    .encode_parent_code(
      if (.has_id(parent_id)) pool[[parent_id]] else NULL,
      n_marker
    )
  })
  codes[match(ids, unique_ids)]
}

# Combine the two parent-side encodings into one index vector. The expression
# is word for word the line inside `.candidate_from_cache()`; the batch
# reduction rebuilds indices block by block through this copy rather than
# writing it again elsewhere.
.parent_index_pair <- function(sire_geno, dam_geno, n_marker) {
  .encode_parent_code(sire_geno, n_marker) +
    4L * (.encode_parent_code(dam_geno, n_marker) - 1L)
}

# Whether the two rows of this candidate passed in by the batch reduction can
# be used directly: a numeric vector whose length equals the state count. Only
# shape is checked, not values — NA in the reduced result is a legitimate
# result (that state has a missing marker) and must not be treated as
# "unusable" and recomputed into readings from the other path.
.cand_reduced_ok <- function(reduced, n_state) {
  is.list(reduced) &&
    is.numeric(reduced$loglik) && length(reduced$loglik) == n_state &&
    is.numeric(reduced$effective) && length(reduced$effective) == n_state
}

.candidate_from_cache <- function(cache, spec, sire_geno, dam_geno,
                                       state_background = NULL,
                                       trusted = FALSE,
                                       parent_index = NULL,
                                       support = TRUE,
                                       reduced = NULL) {
  n_marker <- dim(cache$contribution)[[1L]]
  if (is.null(parent_index)) {
    parent_index <- .parent_index_pair(sire_geno, dam_geno, n_marker)
  }
  n_state <- nrow(spec$state)
  if (is.null(state_background)) {
    state_background <- vapply(seq_len(n_state), function(state_index) {
      sum(spec$weighted_background[!spec$state[state_index, ]])
    }, numeric(1))
  }
  # The two reduced rows are dispatched by `.cand_kernel_reduce()`: when
  # eligibility passes it uses the compiled kernel, otherwise it runs the
  # pure-R index construction and `colSums` exactly as before the change. The
  # raw `loglik` bytes are the same on both paths; `effective` is guaranteed at
  # the exit by the `as.integer()` on the next line, and the intermediate
  # double's quiet bit differs on NA columns (approved report §9:
  # `a20700000000f87f` versus `a20700000000f07f`), which is not normalised.
  # Background addition and post-processing stay in R and do not move into the
  # accumulator.
  #
  # `reduced` holds the two rows already computed for this candidate by the
  # batch reduction. They are used only when shape and state count both match;
  # otherwise the original dispatch recomputes them, so the answer comes from
  # the same path and no reading is affected.
  if (!.cand_reduced_ok(reduced, n_state)) reduced <- NULL
  if (is.null(reduced)) {
    reduced <- if (isTRUE(trusted)) {
      .cand_reduce_trusted(
        contribution = cache$contribution,
        effective = cache$effective,
        parent_index = parent_index,
        n_state = n_state
      )
    } else {
      .cand_kernel_reduce(
        contribution = cache$contribution,
        effective = cache$effective,
        parent_index = parent_index,
        n_state = n_state
      )
    }
  }
  state_loglik <- reduced$loglik + state_background
  log_weight <- state_loglik + spec$state_log_prior
  marginal <- .log_sum_exp_values(log_weight)
  # The support fields are read only for the registered candidate's row
  # (`.parent_bundle_row()`: `valid_posterior` counts support reference siblings and
  # computes `support_weight`, `effective` enters the state decision). Other
  # candidates have only `$loglik` taken, and the whole post-processing block
  # is skipped; `loglik` itself is still computed above, bitwise unchanged.
  if (!isTRUE(support)) {
    return(list(
      loglik = marginal,
      effective = NA_integer_,
      valid_posterior = NULL,
      state_count = spec$state_count,
      state_space_exceeded = FALSE,
      background_loglik = spec$background_loglik,
      bundle_log_bf = marginal - spec$background_loglik
    ))
  }
  state_effective <- as.integer(reduced$effective)

  posterior <- numeric(n_state)
  finite <- is.finite(log_weight)
  if (any(finite)) {
    posterior[finite] <- exp(log_weight[finite] - marginal)
  }
  valid_posterior <- if (ncol(spec$state) == 0L) {
    numeric(0)
  } else {
    colSums(spec$state * posterior)
  }
  all_valid <- if (ncol(spec$state) == 0L) {
    1L
  } else {
    which(rowSums(spec$state) == ncol(spec$state))[[1L]]
  }

  list(
    loglik = marginal,
    effective = state_effective[[all_valid]],
    valid_posterior = valid_posterior,
    state_count = spec$state_count,
    state_space_exceeded = FALSE,
    background_loglik = spec$background_loglik,
    bundle_log_bf = marginal - spec$background_loglik
  )
}

# Note that `.bundle_marginal()` calls `likelihood(valid)` n_state times,
# once per state, and only the `child_ids` / `child_weight` subsets differ:
# `prior` / `emission` / `background_obs` / `offspring_probability` are
# **independent of the subset**, yet the original recomputed the whole set
# n_state times. With `precompute` passed through they are computed once.
# Bitwise equivalence is unaffected — what is reused is the same batch of
# doubles produced by the same function with the same arguments.
.bundle_half_sib_loglik <- function(genotype, spec,
                                         shared_parent_geno,
                                         shared_role,
                                         population_af, error_rate,
                                         ref_sib_contamination,
                                         precompute = NULL,
                                         static = NULL) {
  .bundle_marginal(spec, function(valid) {
    .shared_parent_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[valid],
      child_weight = spec$child_weight[valid],
      shared_parent_geno = shared_parent_geno,
      shared_role = shared_role,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      precompute = precompute,
      static = static
    )
  })
}

.sibling_static_parent_values <- function(marker, population_af, error_rate,
                                               transmission, state_only = FALSE) {
  prior <- .hwe_probs(population_af[[marker]])
  emission <- .genotype_emission(error_rate[[marker]])
  if (state_only) {
    return(list(prior = prior, emission = emission))
  }
  list(
    prior = prior,
    emission = emission,
    background_obs = as.numeric(prior %*% emission),
    offspring_probability = lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
  )
}

# H4: the family-independent layer at one marker. The parent log states in the
# static layer cover only the combination where **both parent observations are
# missing**; when a parent observation is present, sweep as before and never
# substitute a static value. When `static` is NULL every field is computed in
# place, bitwise identical to before the change.
.offspring_marker_layer <- function(marker, genotype, child_genotype,
                                         observed_index, sire_geno, dam_geno,
                                         transmission, population_af, error_rate,
                                         ref_sib_contamination, static) {
  cached <- if (is.null(static)) NULL else static(marker)
  prior <- if (is.null(cached)) {
    .hwe_probs(population_af[[marker]])
  } else {
    cached$prior
  }
  emission <- if (is.null(cached)) {
    .genotype_emission(error_rate[[marker]])
  } else {
    cached$emission
  }
  background_obs <- if (is.null(cached)) {
    as.numeric(prior %*% emission)
  } else {
    cached$background_obs
  }
  emission_log <- if (is.null(cached)) {
    .offspring_emission_log(
      transmission, emission, background_obs, ref_sib_contamination,
      child_genotype[observed_index, marker]
    )
  } else {
    cached$full_emission_log
  }
  if (!is.null(cached) && is.null(cached$prior) &&
        (!is.null(sire_geno) || !is.null(dam_geno))) {
    parent_values <- .sibling_static_parent_values(
      marker, population_af, error_rate, transmission, state_only = TRUE
    )
    prior <- parent_values$prior
    emission <- parent_values$emission
  }
  sire_observed <- if (is.null(sire_geno)) NA_real_ else sire_geno[[marker]]
  dam_observed <- if (is.null(dam_geno)) NA_real_ else dam_geno[[marker]]
  if (!is.null(cached) && is.null(sire_geno) && is.null(dam_geno)) {
    return(list(
      sire_observed = sire_observed,
      dam_observed = dam_observed,
      parent_log_state = cached$parent_log_state,
      parent_normalizer = cached$parent_normalizer,
      emission_log = emission_log
    ))
  }
  parent_log_state <- outer(log(prior), log(prior), "+")
  if (!is.na(sire_observed)) {
    parent_log_state <- sweep(
      parent_log_state,
      1L,
      log(emission[, sire_observed + 1L]),
      "+"
    )
  }
  if (!is.na(dam_observed)) {
    parent_log_state <- sweep(
      parent_log_state,
      2L,
      log(emission[, dam_observed + 1L]),
      "+"
    )
  }
  parent_normalizer <- .log_sum_exp(
    parent_log_state,
    family_id = "BUNDLE",
    marker_id = colnames(genotype)[[marker]]
  )
  list(
    sire_observed = sire_observed,
    dam_observed = dam_observed,
    parent_log_state = parent_log_state,
    parent_normalizer = parent_normalizer,
    emission_log = emission_log
  )
}

.shared_offspring_loglik <- function(genotype, child_ids, child_weight,
                                          sire_geno, dam_geno,
                                          population_af, error_rate,
                                          ref_sib_contamination,
                                          cavity = FALSE,
                                          static = NULL) {
  if (length(child_ids) == 0L) {
    return(.empty_cavity_result(child_ids, cavity))
  }
  if (!is.null(static)) {
    # Internal invariant: the static layer and the genotype must come from the
    # same input (the same meaning as the `n_marker` check for `precompute`).
    # On a mismatch the computed numbers would come from a different set of
    # frequencies, with no indication at all.
    stopifnot(identical(attr(static, "n_marker"), ncol(genotype)))
  }

  transmission <- .transmission_array()
  child_genotype <- genotype[child_ids, , drop = FALSE]
  loglik <- 0
  effective <- 0L
  cavity_loglik <- if (cavity) {
    stats::setNames(numeric(length(child_ids)), child_ids)
  } else {
    NULL
  }
  for (marker in seq_len(ncol(genotype))) {
    observed_index <- which(!is.na(child_genotype[, marker]))
    if (length(observed_index) == 0L) {
      next
    }
    layer <- .offspring_marker_layer(
      marker = marker,
      genotype = genotype,
      child_genotype = child_genotype,
      observed_index = observed_index,
      sire_geno = sire_geno,
      dam_geno = dam_geno,
      transmission = transmission,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
    parent_log_state <- layer$parent_log_state
    parent_normalizer <- layer$parent_normalizer
    emission_log <- layer$emission_log
    sire_observed <- layer$sire_observed
    dam_observed <- layer$dam_observed
    joint_log_state <- parent_log_state
    contribution <- vector("list", length(observed_index))
    for (position in seq_along(observed_index)) {
      child <- observed_index[[position]]
      observed <- child_genotype[child, marker]
      contribution[[position]] <- child_weight[[child]] *
        emission_log[[observed + 1L]]
      joint_log_state <- joint_log_state + contribution[[position]]
    }
    joint_normalizer <- .log_sum_exp(
      joint_log_state,
      family_id = "BUNDLE",
      marker_id = colnames(genotype)[[marker]]
    )
    loglik <- loglik + joint_normalizer - parent_normalizer
    if (cavity) {
      cavity_loglik <- cavity_loglik +
        .cavity_marker_increment(
          joint_log_state, parent_log_state, joint_normalizer,
          parent_normalizer, contribution, observed_index,
          length(child_ids)
        )
    }
    parent_informative <- !is.na(sire_observed) || !is.na(dam_observed)
    effective <- effective + as.integer(
      parent_informative || length(observed_index) >= 2L
    )
  }
  .cavity_result(loglik, effective, cavity_loglik, cavity)
}

# Per-marker log emission for each observed dosage, computed once per marker
# instead of once per child. Only the dosages actually present are built.
#
# `offspring_probability` is an optional per-dosage lookup table (taken from
# `.bundle_precompute()$offspring_probability[[marker]]`). When given, it
# reads `[[observed + 1L]]` directly and saves the repeated evaluation in
# `.offspring_obs_prob()`; when not given, compute in place — both paths
# call the same function with the same `transmission` / `emission` /
# `observed`, so the doubles are bitwise identical. This is the same convention
# as the parameter of the same name in `.shared_parent_emit_log()`.
.offspring_emission_log <- function(transmission, emission, background_obs,
                                         ref_sib_contamination, observed_values,
                                         offspring_probability = NULL) {
  lookup <- vector("list", 3L)
  for (observed in unique(observed_values)) {
    index <- observed + 1L
    family_probability <- if (is.null(offspring_probability)) {
      .offspring_obs_prob(
        transmission,
        emission,
        observed
      )
    } else {
      offspring_probability[[index]]
    }
    lookup[[index]] <- log(
      (1 - ref_sib_contamination) * family_probability +
        ref_sib_contamination * background_obs[[index]]
    )
  }
  lookup
}

# Exact leave-one-out increments. The joint log state is additive over children,
# so removing one child is a subtraction. Degenerate markers where a child
# contributes `-Inf` (only reachable at `error_rate = 0`) are re-summed
# explicitly so the result stays identical to a full recomputation.
.cavity_marker_increment <- function(joint_log_state, parent_log_state,
                                          joint_normalizer, parent_normalizer,
                                          contribution, observed_index,
                                          n_child) {
  increment <- rep(joint_normalizer - parent_normalizer, n_child)
  subtractable <- all(vapply(contribution, function(x) all(is.finite(x)), logical(1)))
  for (position in seq_along(observed_index)) {
    peer_log_state <- if (subtractable) {
      joint_log_state - contribution[[position]]
    } else {
      Reduce(`+`, contribution[-position], parent_log_state)
    }
    increment[observed_index[[position]]] <-
      .log_sum_exp_values(peer_log_state) - parent_normalizer
  }
  increment
}

.empty_cavity_result <- function(child_ids, cavity) {
  if (!cavity) {
    return(list(loglik = 0, effective = 0L))
  }
  list(
    loglik = 0,
    effective = 0L,
    cavity_loglik = stats::setNames(numeric(length(child_ids)), child_ids)
  )
}

.cavity_result <- function(loglik, effective, cavity_loglik, cavity) {
  if (!cavity) {
    return(list(loglik = loglik, effective = effective))
  }
  list(loglik = loglik, effective = effective, cavity_loglik = cavity_loglik)
}

# H4: the static value at one marker under the shared-single-parent model. The
# cached log states hold only when the shared parent's genotype is missing;
# when a genotype is given, sweep as before. The static table covers only the
# sire path used by sibling-bundle checks; the dam path keeps `crossprod()` as
# before, and the two paths are not merged on grounds of mathematical symmetry.
.shared_parent_layer <- function(marker, child_genotype,
                                      observed_index,
                                      shared_parent_geno, shared_role,
                                      transmission, population_af,
                                      error_rate, ref_sib_contamination,
                                      precompute, static) {
  # When both `static` and `precompute` are given, `static` wins: it is built
  # per marker by the same constructor and costs only the first read. No call
  # site passes both today (the oracle has no `precompute` formal); this order
  # only keeps future parameter additions from being misread.
  cached <- if (is.null(static)) NULL else static(marker)
  if (!is.null(cached)) {
    prior <- cached$prior
    emission <- cached$emission
    background_obs <- cached$background_obs
    offspring_probability <- cached$offspring_probability
  } else if (is.null(precompute)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    background_obs <- as.numeric(prior %*% emission)
    offspring_probability <- NULL
  } else {
    prior <- precompute$prior[[marker]]
    emission <- precompute$emission[[marker]]
    background_obs <- precompute$background_obs[[marker]]
    offspring_probability <- precompute$offspring_probability[[marker]]
  }
  if (!is.null(cached) && is.null(cached$prior) &&
        (!is.null(shared_parent_geno) || !identical(shared_role, "sire"))) {
    parent_values <- .sibling_static_parent_values(
      marker, population_af, error_rate, transmission,
      state_only = !is.null(shared_parent_geno) && identical(shared_role, "sire")
    )
    prior <- parent_values$prior
    emission <- parent_values$emission
    background_obs <- parent_values$background_obs
    offspring_probability <- parent_values$offspring_probability
  }
  shared_observed <- if (is.null(shared_parent_geno)) {
    NA_real_
  } else {
    shared_parent_geno[[marker]]
  }
  if (!is.null(cached) && is.null(shared_parent_geno)) {
    shared_log_state <- cached$shared_parent_log_state
    parent_normalizer <- cached$shared_parent_normalizer
  } else {
    shared_log_state <- log(prior)
    if (!is.na(shared_observed)) {
      shared_log_state <- shared_log_state +
        log(emission[, shared_observed + 1L])
    }
    parent_normalizer <- .log_sum_exp_values(shared_log_state)
  }
  emission_log <- if (!is.null(cached) && identical(shared_role, "sire")) {
    cached$sire_emission_log
  } else {
    .shared_parent_emit_log(
      transmission, emission, prior, background_obs, ref_sib_contamination,
      shared_role, child_genotype[observed_index, marker],
      offspring_probability = offspring_probability
    )
  }
  list(
    shared_observed = shared_observed,
    shared_log_state = shared_log_state,
    parent_normalizer = parent_normalizer,
    emission_log = emission_log
  )
}

.shared_parent_loglik <- function(genotype, child_ids, child_weight,
                                       shared_parent_geno, shared_role,
                                       population_af, error_rate,
                                       ref_sib_contamination,
                                       cavity = FALSE,
                                       precompute = NULL,
                                       static = NULL) {
  shared_role <- match.arg(shared_role, c("sire", "dam"))
  if (length(child_ids) == 0L) {
    return(.empty_cavity_result(child_ids, cavity))
  }
  if (!is.null(static)) {
    # The same meaning as the `n_marker` check for `precompute`: the static
    # layer and the genotype must come from the same input.
    stopifnot(identical(attr(static, "n_marker"), ncol(genotype)))
  }
  # `precompute` has the same three states as in
  # `.bundle_candidate_cache()`: NULL = build in place (backward
  # compatible, and the control path for the equivalence regression); list =
  # use directly; function = read on demand.
  #
  # Safe reuse requires that this precomputation was built with the **same**
  # `population_af` / `error_rate`. At the only current call site,
  # `.score_parent_candidates()`, the precomputation and the two
  # parameters passed to this function both come from the same `control`, so
  # the premise holds by construction. The `stopifnot` below catches only the
  # coarsest mismatch, "marker counts do not match" — an internal invariant,
  # not user input.
  if (is.function(precompute)) {
    precompute <- precompute()
  }
  if (!is.null(precompute)) {
    stopifnot(identical(precompute$n_marker, ncol(genotype)))
  }

  transmission <- .transmission_array()
  child_genotype <- genotype[child_ids, , drop = FALSE]
  loglik <- 0
  effective <- 0L
  cavity_loglik <- if (cavity) {
    stats::setNames(numeric(length(child_ids)), child_ids)
  } else {
    NULL
  }
  for (marker in seq_len(ncol(genotype))) {
    observed_index <- which(!is.na(child_genotype[, marker]))
    if (length(observed_index) == 0L) {
      next
    }
    layer <- .shared_parent_layer(
      marker = marker,
      child_genotype = child_genotype,
      observed_index = observed_index,
      shared_parent_geno = shared_parent_geno,
      shared_role = shared_role,
      transmission = transmission,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      precompute = precompute,
      static = static
    )
    shared_observed <- layer$shared_observed
    shared_log_state <- layer$shared_log_state
    parent_normalizer <- layer$parent_normalizer
    emission_log <- layer$emission_log
    joint_log_state <- shared_log_state
    contribution <- vector("list", length(observed_index))
    for (position in seq_along(observed_index)) {
      child <- observed_index[[position]]
      observed <- child_genotype[child, marker]
      contribution[[position]] <- child_weight[[child]] *
        emission_log[[observed + 1L]]
      joint_log_state <- joint_log_state + contribution[[position]]
    }
    joint_normalizer <- .log_sum_exp_values(joint_log_state)
    loglik <- loglik + joint_normalizer - parent_normalizer
    if (cavity) {
      cavity_loglik <- cavity_loglik +
        .cavity_marker_increment(
          joint_log_state, shared_log_state, joint_normalizer,
          parent_normalizer, contribution, observed_index,
          length(child_ids)
        )
    }
    effective <- effective + as.integer(
      !is.na(shared_observed) || length(observed_index) >= 2L
    )
  }
  .cavity_result(loglik, effective, cavity_loglik, cavity)
}

# Per-marker log emission for the shared-single-parent model, built once per
# marker for each observed dosage rather than once per child.
#
# `offspring_probability` is an optional per-dosage lookup table (taken from
# `.bundle_precompute()$offspring_probability[[marker]]`). When given, it
# reads `[[observed + 1L]]` directly and saves the repeated evaluation in
# `.offspring_obs_prob()`; when not given, compute in place — both paths
# call the same function with the same `transmission` / `emission` /
# `observed`, so the doubles are bitwise identical.
.shared_parent_emit_log <- function(transmission, emission, prior,
                                             background_obs,
                                             ref_sib_contamination, shared_role,
                                             observed_values,
                                             offspring_probability = NULL) {
  lookup <- vector("list", 3L)
  for (observed in unique(observed_values)) {
    index <- observed + 1L
    family_probability <- if (is.null(offspring_probability)) {
      .offspring_obs_prob(
        transmission,
        emission,
        observed
      )
    } else {
      offspring_probability[[index]]
    }
    child_probability <- if (shared_role == "sire") {
      as.numeric(family_probability %*% prior)
    } else {
      as.numeric(crossprod(prior, family_probability))
    }
    lookup[[index]] <- log(
      (1 - ref_sib_contamination) * child_probability +
        ref_sib_contamination * background_obs[[index]]
    )
  }
  lookup
}

.log_sum_exp_values <- function(x) {
  finite <- is.finite(x)
  if (!any(finite)) {
    return(-Inf)
  }
  maximum <- max(x[finite])
  maximum + log(sum(exp(x[finite] - maximum)))
}

.split_partition_count <- function(n_child) {
  if (n_child < 4L) {
    return(0)
  }
  sum(vapply(seq.int(2L, n_child - 2L), function(left_size) {
    choose(n_child - 1L, left_size - 1L)
  }, numeric(1)))
}

.split_partitions <- function(child_ids) {
  n_child <- length(child_ids)
  if (n_child < 4L) {
    return(list())
  }

  partition <- list()
  remaining <- seq.int(2L, n_child)
  for (left_size in seq.int(2L, n_child - 2L)) {
    selected <- utils::combn(
      remaining,
      left_size - 1L,
      simplify = FALSE
    )
    for (choice in selected) {
      left <- c(1L, choice)
      right <- setdiff(seq_len(n_child), left)
      label <- paste0(
        paste(child_ids[left], collapse = "|"),
        " / ",
        paste(child_ids[right], collapse = "|")
      )
      partition[[length(partition) + 1L]] <- list(
        left = left,
        right = right,
        label = label
      )
    }
  }
  partition
}

.relation_validity_spec <- function(
  genotype, child_ids, child_weight, population_af, error_rate,
  ref_sib_mislabel_prior, max_bundle_states) {
  n_child <- length(child_ids)
  n_validity <- if (n_child >= 3L) n_child + 1L else 1L
  partition_count <- .split_partition_count(n_child)
  joint_state_count <- 2 * n_validity + partition_count + 1
  if (!is.finite(joint_state_count) || joint_state_count > max_bundle_states) {
    return(list(
      exceeded = TRUE,
      state_count = joint_state_count,
      partition_count = partition_count,
      child_ids = child_ids,
      child_weight = child_weight
    ))
  }

  spec <- .bundle_state_spec(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    enumerate_states = FALSE
  )
  state <- matrix(
    TRUE,
    nrow = n_validity,
    ncol = n_child,
    dimnames = list(NULL, child_ids)
  )
  state_log_prior <- 0
  if (n_child >= 3L) {
    for (child in seq_len(n_child)) {
      state[child + 1L, child] <- FALSE
    }
    state_log_prior <- c(
      n_child * log1p(-ref_sib_mislabel_prior),
      rep(
        log(ref_sib_mislabel_prior) +
          (n_child - 1L) * log1p(-ref_sib_mislabel_prior),
        n_child
      )
    )
    state_log_prior <- state_log_prior -
      .log_sum_exp_values(state_log_prior)
  }
  spec$state <- state
  spec$state_log_prior <- state_log_prior
  spec$state_count <- joint_state_count
  spec$partition_count <- partition_count
  spec
}

.split_relation_loglik <- function(
  genotype, spec, population_af, error_rate, ref_sib_contamination,
  static = NULL) {
  partition <- .split_partitions(spec$child_ids)
  if (length(partition) == 0L) {
    return(list(
      loglik = -Inf,
      effective = 0L,
      partition_count = 0L,
      best_partition = NA_character_,
      runner_up_partition = NA_character_,
      best_partition_posterior = NA_real_,
      runner_up_partition_posterior = NA_real_,
      search_coverage = NA_real_
    ))
  }

  fit <- lapply(partition, function(candidate) {
    left <- .shared_offspring_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[candidate$left],
      child_weight = spec$child_weight[candidate$left],
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
    right <- .shared_offspring_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[candidate$right],
      child_weight = spec$child_weight[candidate$right],
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
    list(
      loglik = left$loglik + right$loglik,
      effective = min(left$effective, right$effective)
    )
  })
  score <- vapply(fit, `[[`, numeric(1), "loglik")
  effective <- vapply(fit, `[[`, integer(1), "effective")
  label <- vapply(partition, `[[`, character(1), "label")
  names(score) <- label
  posterior <- .normalize_log_weights(score)
  order <- order(-score, label)
  best <- order[[1L]]
  runner_up <- if (length(order) >= 2L) order[[2L]] else NA_integer_

  list(
    loglik = .log_sum_exp_values(score) - log(length(score)),
    effective = effective[[best]],
    partition_count = length(partition),
    best_partition = label[[best]],
    runner_up_partition = if (is.na(runner_up)) NA_character_ else label[[runner_up]],
    best_partition_posterior = posterior[[best]],
    runner_up_partition_posterior = if (is.na(runner_up)) {
      NA_real_
    } else {
      posterior[[runner_up]]
    },
    search_coverage = 1
  )
}

.bundle_relation_oracle <- function(
  genotype, child_ids, child_weight, population_af, error_rate,
  ref_sib_contamination, ref_sib_mislabel_prior, max_bundle_states,
  static = NULL) {
  spec <- .relation_validity_spec(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states
  )
  if (isTRUE(spec$exceeded)) {
    return(list(
      exceeded = TRUE,
      state_count = spec$state_count,
      partition_count = spec$partition_count,
      explored_mass_lower = 0,
      unexplored_mass_upper = 1,
      winner_certified = FALSE
    ))
  }

  full_sib <- .bundle_candidate_loglik(
    genotype = genotype,
    spec = spec,
    sire_geno = NULL,
    dam_geno = NULL,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    static = static
  )
  half_sib <- .bundle_half_sib_loglik(
    genotype = genotype,
    spec = spec,
    shared_parent_geno = NULL,
    shared_role = "sire",
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    static = static
  )
  split <- .split_relation_loglik(
    genotype = genotype,
    spec = spec,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    static = static
  )
  score <- c(
    full_sib = full_sib$loglik,
    half_sib = half_sib$loglik,
    split = split$loglik,
    unrelated = spec$background_loglik
  )
  active <- is.finite(score)
  log_prior <- rep(-Inf, length(score))
  log_prior[active] <- -log(sum(active))
  posterior <- .normalize_log_weights(score + log_prior)
  order <- .rank_hypotheses(score + log_prior)
  best_index <- order[[1L]]
  runner_up_index <- order[[2L]]
  best_relationship <- names(score)[[best_index]]
  relationship_gap <- score[[best_index]] - score[[runner_up_index]]
  full_sib_gap <- full_sib$loglik - max(score[names(score) != "full_sib"])
  effective <- c(
    full_sib = full_sib$effective,
    half_sib = half_sib$effective,
    split = split$effective,
    unrelated = sum(colSums(!is.na(genotype[child_ids, , drop = FALSE])) > 0L)
  )
  valid_posterior <- switch(best_relationship,
    full_sib = full_sib$valid_posterior,
    half_sib = half_sib$valid_posterior,
    split = rep(1, length(child_ids)),
    unrelated = rep(0, length(child_ids))
  )
  suggested_outlier <- NA_character_
  if (best_relationship %in% c("full_sib", "half_sib") &&
        length(child_ids) >= 3L) {
    outlier_index <- which.min(valid_posterior)
    if (1 - valid_posterior[[outlier_index]] >= 0.5) {
      suggested_outlier <- child_ids[[outlier_index]]
    }
  }

  list(
    exceeded = FALSE,
    score = score,
    posterior = posterior,
    best_relationship = best_relationship,
    relationship_gap = relationship_gap,
    full_sib_gap = full_sib_gap,
    full_sib = full_sib,
    half_sib = half_sib,
    split = split,
    valid_posterior = valid_posterior,
    suggested_outlier = suggested_outlier,
    effective = effective[[best_relationship]],
    state_count = spec$state_count,
    partition_count = spec$partition_count,
    relationship_prior_source = "equal_truth_oracle",
    explored_mass_lower = 1,
    unexplored_mass_upper = 0,
    winner_certified = TRUE
  )
}
