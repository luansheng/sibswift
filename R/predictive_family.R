# ============================================================================
# predictive_family.R — Family posterior-predictive model construction
# ============================================================================
#
# Owns .bfm_* family-model setup and stepping, .build_family_models(), H3
# marker stepping, static-cache planning, expected-conflict probability setup,
# and family marker/evidence state.

# The cache plans, base and reference-sibling containers, observation arrays
# and compiled-kernel handle are prepared together. The caller binds the
# returned names into its own frame and drops the list, so the marker loop
# writes into the containers without an extra shared reference.
.bfm_setup <- function(genotype, parent_entries, ref_sib_table, family_ids,
                       population_af, error_rate, ref_sib_contamination,
                       return_log_state, static_cache, static_family_axis,
                       static_family_index, return_conflict_probability) {
  n_family <- length(family_ids)
  n_marker <- ncol(genotype)
  transmission <- .transmission_array()
  # The ref_check path passes the cache created for one
  # `check_reference_records()` call (design 10.5.8.2). Every other caller
  # leaves it `NULL`; those builds use the uncached input assembly, which the
  # H3 entry supports as well.
  #
  # A partial ref_check build (design 10.5.8.3) asks for a subset of the
  # families but reads the container laid out along the full family axis; it
  # passes that axis and the subset's positions in it. Both arguments default
  # to `NULL`.
  cache_active <- !is.null(static_cache)
  family_axis <- if (is.null(static_family_axis)) {
    family_ids
  } else {
    static_family_axis
  }
  family_slot <- if (is.null(static_family_index)) {
    seq_along(family_ids)
  } else {
    static_family_index
  }
  base_plan <- if (cache_active) {
    .static_base_prepare(
      static_cache, genotype, parent_entries, family_ids,
      population_af, error_rate,
      family_axis = family_axis, family_index = family_slot
    )
  } else {
    NULL
  }
  ref_sib_plan <- if (cache_active) {
    .static_ref_sib_prepare(
      static_cache, genotype, population_af, error_rate,
      ref_sib_contamination
    )
  } else {
    NULL
  }
  # Everything a build has to write is filled in local, unshared containers
  # and committed once after the marker loop. Subassigning into a container
  # bound in the cache environment copies the whole container on every write,
  # which at 78 families x 10,209 markers turns a 100-second build into hours
  # (design 10.5.8.2). Binding a cached container that a partial rebuild has to
  # change costs one copy; that is the only copy a build makes.
  base_reuse <- cache_active && base_plan$reuse
  base_changed <- cache_active && any(!base_plan$reuse_family)
  # The stored block is laid out along the full family axis, so a subset build
  # only yields a complete block when every axis family was rebuilt -- which a
  # cold build of a subset never does. In that case the cache stays empty and
  # the next use rebuilds; content is never committed under a valid key while
  # slots outside the subset still hold `NA`.
  base_complete <- cache_active &&
    (base_reuse || identical(family_ids, family_axis))
  base_state <- NULL
  base_background <- NULL
  base_evidence <- NULL
  if (cache_active) {
    if (base_reuse) {
      base_state <- static_cache$base_log_state
      base_background <- static_cache$base_log_background
      base_evidence <- static_cache$base_has_evidence
    } else {
      n_axis <- length(family_axis)
      base_state <- array(
        NA_real_,
        dim = c(n_axis, n_marker, 3L, 3L),
        dimnames = list(
          family_axis,
          colnames(genotype),
          sire_genotype = c("0", "1", "2"),
          dam_genotype = c("0", "1", "2")
        )
      )
      base_background <- matrix(
        NA_real_,
        nrow = n_axis,
        ncol = n_marker,
        dimnames = list(family_axis, colnames(genotype))
      )
      base_evidence <- matrix(
        NA,
        nrow = n_axis,
        ncol = n_marker,
        dimnames = list(family_axis, colnames(genotype))
      )
    }
  }
  ref_sib_rebuild <- cache_active && !ref_sib_plan$reuse
  ref_sib_table_local <- if (ref_sib_rebuild) {
    array(NA_real_, dim = c(n_marker, 3L, 3L, 3L))
  } else {
    NULL
  }
  predictive_obs <- array(
    NA_real_,
    dim = c(n_family, n_marker, 3L),
    dimnames = list(family_ids, colnames(genotype), c("0", "1", "2"))
  )
  paternal_half_sib_obs <- predictive_obs
  maternal_half_sib_obs <- predictive_obs
  background_obs <- matrix(
    NA_real_,
    nrow = n_marker,
    ncol = 3L,
    dimnames = list(colnames(genotype), c("0", "1", "2"))
  )
  informative <- matrix(
    FALSE,
    nrow = n_family,
    ncol = n_marker,
    dimnames = list(family_ids, colnames(genotype))
  )
  relationship_informative <- informative
  record_log_bf <- stats::setNames(numeric(n_family), family_ids)
  family_log_state <- if (return_log_state) {
    array(
      NA_real_,
      dim = c(n_family, n_marker, 3L, 3L),
      dimnames = list(
        family_ids,
        colnames(genotype),
        sire_genotype = c("0", "1", "2"),
        dam_genotype = c("0", "1", "2")
      )
    )
  } else {
    NULL
  }
  ref_sib_geno <- if (nrow(ref_sib_table) > 0L) {
    attr(ref_sib_table, "geno")
  } else {
    NULL
  }
  # Design 4.2.2: the expected conflict probability for one family and marker
  # is the posterior-predictive mass on offspring dosages outside the set the
  # observed parents can produce. The allowed set depends only on the two
  # observed dosages, so its three values are looked up from the same helper
  # the conflict matrix uses rather than recomputed family by family.
  probability_state <- .ec_probability_setup(
    return_conflict_probability, family_ids, colnames(genotype)
  )
  conflict_probability <- probability_state$conflict_probability
  allowed_grid <- probability_state$allowed_grid
  # Drop the list's reference so the cells below update without copying.
  rm(probability_state)

  # A family's reference-sibling rows are the same for every one of its markers, so the
  # lookup runs once per family instead of once per cell. It is the same
  # `which()` on the same table with the same id, and it returns exactly the
  # vector the per-cell call would have built; nothing here sorts, merges or
  # re-indexes the table.
  ref_sib_index_by_family <- lapply(family_ids, function(family_id) {
    which(ref_sib_table$family_id == family_id)
  })

  # The compiled kernel's choice is made once at the start of construction
  # (pre-registration §6.3): eligibility, address ranges, and the family axis
  # are all decided here. With the default option "r" the original R path is
  # used; `active` is then FALSE, and every per-marker branch below takes the
  # original branch, with the formula and order unchanged.
  h3 <- .h3_begin(
    parent_entries = parent_entries,
    family_ids = family_ids,
    n_marker = n_marker,
    ref_sib_geno = ref_sib_geno,
    ref_sib_table = ref_sib_table,
    ref_sib_index_by_family = ref_sib_index_by_family,
    reuse_family = if (cache_active) base_plan$reuse_family else NULL,
    transmission = transmission,
    allowed_grid = allowed_grid
  )

  list(
    n_family = n_family,
    n_marker = n_marker,
    transmission = transmission,
    cache_active = cache_active,
    family_axis = family_axis,
    family_slot = family_slot,
    base_plan = base_plan,
    ref_sib_plan = ref_sib_plan,
    base_reuse = base_reuse,
    base_changed = base_changed,
    base_complete = base_complete,
    base_state = base_state,
    base_background = base_background,
    base_evidence = base_evidence,
    ref_sib_rebuild = ref_sib_rebuild,
    ref_sib_table_local = ref_sib_table_local,
    predictive_obs = predictive_obs,
    paternal_half_sib_obs = paternal_half_sib_obs,
    maternal_half_sib_obs = maternal_half_sib_obs,
    background_obs = background_obs,
    informative = informative,
    relationship_informative = relationship_informative,
    record_log_bf = record_log_bf,
    family_log_state = family_log_state,
    ref_sib_geno = ref_sib_geno,
    conflict_probability = conflict_probability,
    allowed_grid = allowed_grid,
    ref_sib_index_by_family = ref_sib_index_by_family,
    h3 = h3
  )
}

# One marker's reference-sibling table step. The rebuild branch returns both
# the probability table used by the R path and the local block to store; the
# cache branch reads the stored slice; a call without a cache has neither.
.bfm_marker_ref_sib <- function(ref_sib_rebuild, cache_active, static_cache,
                                transmission, emission, background,
                                ref_sib_contamination, marker) {
  if (ref_sib_rebuild) {
    block <- .static_ref_sib_fill(
      transmission, emission, background, ref_sib_contamination
    )
    return(list(log_probability = block, local_block = block))
  }
  if (cache_active) {
    return(list(
      log_probability = .static_ref_sib_slice(static_cache, marker),
      local_block = NULL
    ))
  }
  list(log_probability = NULL, local_block = NULL)
}

# The base slices the kernel computed for the families it handled at one
# marker. Selecting them together preserves the order `which(h3$compute)`
# returns, which is the order the write-back loop uses.
.bfm_stage1_writes <- function(h3_block, h3, family_slot) {
  families <- which(h3$compute)
  list(
    slot = family_slot[families],
    log_state = h3_block$base_log_state[, , families, drop = FALSE],
    background = h3_block$base_log_background[families],
    evidence = h3_block$base_has_evidence[families]
  )
}

# The payload of a complete kernel marker. The kernel stops at the first family
# whose evidence has probability zero and records the position; the original R
# path raises the same error at the same step, so that one cell is evaluated
# again with the original function, giving the same error at the same position,
# word for word.
.bfm_stage2_payload <- function(h3_block, family_ids, marker_id, n_family,
                                conflict_probability, return_log_state) {
  first_failure <- h3_block$first_failure
  if (first_failure > 0L) {
    .log_sum_exp(
      h3_block$log_state[, , first_failure],
      family_id = family_ids[[first_failure]],
      marker_id = marker_id
    )
  }
  # The kernel orders these three by family first: position
  # `3 * (family - 1) + genotype`. Filling a matrix with `n_family` rows
  # row by row puts `[family, genotype]` back at the same value.
  list(
    predictive_obs = matrix(
      h3_block$predictive, nrow = n_family, byrow = TRUE
    ),
    paternal_half_sib_obs = matrix(
      h3_block$paternal_half_sib, nrow = n_family, byrow = TRUE
    ),
    maternal_half_sib_obs = matrix(
      h3_block$maternal_half_sib, nrow = n_family, byrow = TRUE
    ),
    informative = h3_block$informative,
    relationship_informative = h3_block$relationship_informative,
    record_log_bf = h3_block$record_log_bf,
    conflict_probability = if (is.null(conflict_probability)) {
      NULL
    } else {
      h3_block$conflict_probability
    },
    family_log_state = if (return_log_state) {
      aperm(h3_block$log_state, c(3L, 1L, 2L))
    } else {
      NULL
    }
  )
}

# One family at one marker on the per-family path. The helper only computes;
# the caller writes the returned base slice and state into the containers in
# the same order as before, so no large container is passed through a return
# value.
.bfm_family_step <- function(family, family_id, marker, marker_id, parent,
                             prior, emission, transmission, ref_sib_table,
                             ref_sib_geno, background_obs,
                             ref_sib_contamination, ref_sib_log_probability,
                             ref_sib_index, h3_block, cache_active,
                             static_cache, base_plan, family_slot,
                             allowed_grid, conflict_probability) {
  base <- NULL
  write_base <- FALSE
  # The kernel has already computed this marker's base blocks and written
  # them back into the `base_state` containers; they are not recomputed
  # family by family here. Backfilling on a cache miss was done at the
  # marker level.
  if (is.null(h3_block) && cache_active) {
    if (base_plan$reuse_family[[family]]) {
      base <- .static_base_slice(
        static_cache, family_slot[[family]], marker
      )
    } else {
      base <- .family_marker_base(
        parent, marker, prior, emission, background_obs
      )
      write_base <- TRUE
    }
  }
  state <- if (is.null(h3_block)) {
    .family_marker_state(
      parent = parent,
      family_id = family_id,
      marker = marker,
      marker_id = marker_id,
      prior = prior,
      emission = emission,
      transmission = transmission,
      ref_sib_table = ref_sib_table,
      ref_sib_geno = ref_sib_geno,
      background_obs = background_obs,
      ref_sib_contamination = ref_sib_contamination,
      base = base,
      ref_sib_log_probability = ref_sib_log_probability,
      ref_sib_index = ref_sib_index
    )
  } else {
    .family_evidence_state(
      evidence = list(
        log_state = h3_block$log_state[, , family],
        has_evidence = h3_block$has_evidence[[family]],
        log_background = h3_block$log_background[[family]]
      ),
      family_id = family_id,
      marker_id = marker_id,
      prior = prior,
      emission = emission,
      transmission = transmission,
      background_obs = background_obs
    )
  }
  conflict <- NULL
  if (!is.null(conflict_probability)) {
    sire_observed <- .parent_observation(parent, "sire", marker)
    dam_observed <- .parent_observation(parent, "dam", marker)
    allowed <- if (is.na(sire_observed) || is.na(dam_observed)) {
      rep(TRUE, 3L)
    } else {
      allowed_grid[sire_observed + 1L, dam_observed + 1L, ]
    }
    conflict <- sum(state$predictive[!allowed])
  }
  list(
    state = state,
    base = base,
    write_base = write_base,
    conflict = conflict
  )
}

.build_family_models <- function(genotype, parent_entries, ref_sib_table,
                                      family_ids, population_af, error_rate,
                                      ref_sib_contamination,
                                      return_log_state = FALSE,
                                      static_cache = NULL,
                                      static_family_axis = NULL,
                                      static_family_index = NULL,
                                      return_conflict_probability = FALSE) {
  setup <- .bfm_setup(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = return_log_state,
    static_cache = static_cache,
    static_family_axis = static_family_axis,
    static_family_index = static_family_index,
    return_conflict_probability = return_conflict_probability
  )
  n_family <- setup$n_family
  n_marker <- setup$n_marker
  transmission <- setup$transmission
  cache_active <- setup$cache_active
  family_slot <- setup$family_slot
  base_plan <- setup$base_plan
  ref_sib_plan <- setup$ref_sib_plan
  base_reuse <- setup$base_reuse
  base_changed <- setup$base_changed
  base_complete <- setup$base_complete
  base_state <- setup$base_state
  base_background <- setup$base_background
  base_evidence <- setup$base_evidence
  ref_sib_rebuild <- setup$ref_sib_rebuild
  ref_sib_table_local <- setup$ref_sib_table_local
  predictive_obs <- setup$predictive_obs
  paternal_half_sib_obs <- setup$paternal_half_sib_obs
  maternal_half_sib_obs <- setup$maternal_half_sib_obs
  background_obs <- setup$background_obs
  informative <- setup$informative
  relationship_informative <- setup$relationship_informative
  record_log_bf <- setup$record_log_bf
  family_log_state <- setup$family_log_state
  ref_sib_geno <- setup$ref_sib_geno
  conflict_probability <- setup$conflict_probability
  allowed_grid <- setup$allowed_grid
  ref_sib_index_by_family <- setup$ref_sib_index_by_family
  h3 <- setup$h3
  rm(setup)

  for (marker in seq_len(n_marker)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    background_obs[marker, ] <- as.numeric(prior %*% emission)
    ref_sib <- .bfm_marker_ref_sib(
      ref_sib_rebuild, cache_active, static_cache, transmission, emission,
      background_obs[marker, ], ref_sib_contamination, marker
    )
    ref_sib_log_probability <- ref_sib$log_probability
    if (!is.null(ref_sib$local_block)) {
      ref_sib_table_local[marker, , , ] <- ref_sib$local_block
    }
    # The one column of the reference-sibling table that the kernel needs is shared with
    # the R path. Without a cache the R path computes it per reference sibling; the kernel
    # cannot use that per-individual expression, so it is computed once for the
    # whole table here. This copy goes only to the kernel; the R path's
    # `ref_sib_log_probability` stays as before.
    ref_sib_probability <- .h3_ref_sib_probability(
      h3, ref_sib_log_probability, transmission, emission,
      background_obs[marker, ], ref_sib_contamination
    )
    # The kernel-side choices (families that hit the cache take the base blocks
    # first, the call, and recording a mid-way drop when a table is missing)
    # are all collected in this one call; when inactive it returns NULL
    # immediately and every branch below takes its original branch.
    h3_block <- .h3_marker_block(
      h3, marker, prior, emission, background_obs[marker, ],
      ref_sib_probability, cache_active, static_cache, family_slot,
      record_log_bf = record_log_bf
    )
    if (!is.null(h3_block) && cache_active) {
      writes <- .bfm_stage1_writes(h3_block, h3, family_slot)
      for (i in seq_along(writes$slot)) {
        base_state[writes$slot[[i]], marker, , ] <- writes$log_state[, , i]
        base_background[writes$slot[[i]], marker] <- writes$background[[i]]
        base_evidence[writes$slot[[i]], marker] <- writes$evidence[[i]]
      }
    }
    # Second stage: all families at one marker have been computed in the
    # kernel, and after the whole slice is written back control goes straight
    # to the next marker. The error position and the write-back order are
    # carried by `.bfm_stage2_payload()`.
    if (!is.null(h3_block) && identical(h3$stage, 2L)) {
      payload <- .bfm_stage2_payload(
        h3_block, family_ids, colnames(genotype)[[marker]], n_family,
        conflict_probability, return_log_state
      )
      predictive_obs[, marker, ] <- payload$predictive_obs
      paternal_half_sib_obs[, marker, ] <- payload$paternal_half_sib_obs
      maternal_half_sib_obs[, marker, ] <- payload$maternal_half_sib_obs
      informative[, marker] <- payload$informative
      relationship_informative[, marker] <- payload$relationship_informative
      record_log_bf[] <- payload$record_log_bf
      if (!is.null(payload$conflict_probability)) {
        conflict_probability[, marker] <- payload$conflict_probability
      }
      if (!is.null(payload$family_log_state)) {
        family_log_state[, marker, , ] <- payload$family_log_state
      }
      next
    }
    for (family in seq_along(family_ids)) {
      family_id <- family_ids[[family]]
      parent <- parent_entries[[family_id]]
      step <- .bfm_family_step(
        family = family,
        family_id = family_id,
        marker = marker,
        marker_id = colnames(genotype)[[marker]],
        parent = parent,
        prior = prior,
        emission = emission,
        transmission = transmission,
        ref_sib_table = ref_sib_table,
        ref_sib_geno = ref_sib_geno,
        background_obs = background_obs[marker, ],
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_log_probability = ref_sib_log_probability,
        ref_sib_index = ref_sib_index_by_family[[family]],
        h3_block = h3_block,
        cache_active = cache_active,
        static_cache = static_cache,
        base_plan = base_plan,
        family_slot = family_slot,
        allowed_grid = allowed_grid,
        conflict_probability = conflict_probability
      )
      if (step$write_base) {
        slot <- family_slot[[family]]
        base_state[slot, marker, , ] <- step$base$log_state
        base_background[slot, marker] <- step$base$log_background
        base_evidence[slot, marker] <- step$base$has_evidence
      }
      state <- step$state
      predictive_obs[family, marker, ] <- state$predictive
      if (!is.null(step$conflict)) {
        conflict_probability[family, marker] <- step$conflict
      }
      paternal_half_sib_obs[family, marker, ] <- state$paternal_half_sib
      maternal_half_sib_obs[family, marker, ] <- state$maternal_half_sib
      informative[family, marker] <- state$informative
      relationship_informative[family, marker] <- state$relationship_informative
      record_log_bf[[family_id]] <- record_log_bf[[family_id]] + state$record_log_bf
      if (return_log_state) {
        family_log_state[family, marker, , ] <- state$log_state
      }
    }
  }
  if (cache_active) {
    .static_commit(
      static_cache, base_plan, ref_sib_plan,
      base_state = base_state,
      base_background = base_background,
      base_evidence = base_evidence,
      ref_sib_table_local = ref_sib_table_local,
      base_reuse = base_reuse,
      base_changed = base_changed,
      base_complete = base_complete
    )
  }
  .h3_finish(h3)
  out <- list(
    predictive_obs = predictive_obs,
    paternal_half_sib_obs = paternal_half_sib_obs,
    maternal_half_sib_obs = maternal_half_sib_obs,
    background_obs = background_obs,
    informative = informative,
    relationship_informative = relationship_informative,
    family_log_state = family_log_state,
    record_log_bf = record_log_bf
  )
  out <- .ec_probability_attach(out, conflict_probability)
  out
}
# Two small steps at the kernel entry, split out of the marker loop in
# `.build_family_models()`. Both only make choices and touch no formula:
# when inactive they return unchanged, and when active but missing the reference-sibling
# table they fill it in once for the whole table. They are separate functions
# so the marker loop keeps only one decision, "was a block obtained".
.h3_ref_sib_probability <- function(h3, ref_sib_log_probability, transmission,
                                        emission, background,
                                        ref_sib_contamination) {
  if (!isTRUE(h3$active) || !is.null(ref_sib_log_probability)) {
    return(ref_sib_log_probability)
  }
  .static_ref_sib_fill(
    transmission, emission, background, ref_sib_contamination
  )
}

.h3_marker_block <- function(h3, marker, prior, emission, background,
                                  ref_sib_probability, cache_active,
                                  static_cache, family_slot,
                                  record_log_bf = NULL) {
  if (!isTRUE(h3$active)) {
    return(NULL)
  }
  if (cache_active) {
    for (family in seq_along(h3$compute)) {
      if (!h3$compute[[family]]) {
        .h3_cache_base(h3, static_cache, family_slot, family, marker)
      }
    }
  }
  block <- .h3_block(
    h3, marker, prior, emission, background, ref_sib_probability,
    record_log_bf = record_log_bf
  )
  # While the handle is still active, record the reason the native entry
  # returned no block for an input the R side considered legal.
  if (is.null(block) && isTRUE(h3$active)) {
    .h3_fall_back(
      h3,
      paste(
        "the native H3 entry returned no block for this marker;",
        "an observation may be outside the supported range"
      )
    )
  }
  block
}

# Allocate the optional family-by-marker expected-conflict matrix and the
# 3-by-3-by-3 allowed-offspring lookup. Both are created only when the caller
# asks for them, so the reference check path pays nothing for the diagnostic.
.ec_probability_setup <- function(requested, family_ids,
                                             marker_ids) {
  if (!requested) {
    return(list(conflict_probability = NULL, allowed_grid = NULL))
  }
  conflict_probability <- matrix(
    0,
    nrow = length(family_ids),
    ncol = length(marker_ids),
    dimnames = list(family_ids, marker_ids)
  )
  allowed_grid <- array(
    FALSE,
    dim = c(3L, 3L, 3L),
    dimnames = list(0:2, 0:2, 0:2)
  )
  for (sire in 0:2) {
    for (dam in 0:2) {
      allowed_grid[sire + 1L, dam + 1L, ] <-
        .compute_allowed_genotypes(sire, dam)[1L, ]
    }
  }
  list(conflict_probability = conflict_probability, allowed_grid = allowed_grid)
}

.ec_probability_attach <- function(out, conflict_probability) {
  if (!is.null(conflict_probability)) {
    out$conflict_probability <- conflict_probability
  }
  out
}

.family_marker_state <- function(parent, family_id, marker, marker_id,
                                      prior, emission, transmission,
                                      ref_sib_table, ref_sib_geno,
                                      background_obs, ref_sib_contamination,
                                      base = NULL,
                                      ref_sib_log_probability = NULL,
                                      ref_sib_index = NULL) {
  evidence <- .family_marker_log_state(
    parent = parent,
    family_id = family_id,
    marker = marker,
    prior = prior,
    emission = emission,
    transmission = transmission,
    ref_sib_table = ref_sib_table,
    ref_sib_geno = ref_sib_geno,
    background_obs = background_obs,
    ref_sib_contamination = ref_sib_contamination,
    base = base,
    ref_sib_log_probability = ref_sib_log_probability,
    ref_sib_index = ref_sib_index
  )
  .family_evidence_state(
    evidence = evidence,
    family_id = family_id,
    marker_id = marker_id,
    prior = prior,
    emission = emission,
    transmission = transmission,
    background_obs = background_obs
  )
}

# The second half of one family's one-marker state, given the evidence block
# (`log_state`, `has_evidence`, `log_background`). Split out so the compiled
# path can hand in a block produced by the kernel instead of recomputing it:
# the arithmetic after the block, P08 through P16, then exists in this one
# place for both paths. Everything here is unchanged from the original body.
.family_evidence_state <- function(evidence, family_id,
                                                    marker_id, prior, emission,
                                                    transmission,
                                                    background_obs) {
  log_state <- evidence$log_state
  has_evidence <- evidence$has_evidence
  normalizer <- .log_sum_exp(
    log_state,
    family_id = family_id,
    marker_id = marker_id
  )
  state_probability <- exp(log_state - normalizer)
  child_probability <- vapply(seq_len(3L), function(genotype) {
    sum(state_probability * transmission[, , genotype])
  }, numeric(1))
  predictive <- .child_emission_product( # nolint: object_usage_linter. # Cross-file helper.
    child_probability,
    emission
  )
  sire_margin <- rowSums(state_probability)
  dam_margin <- colSums(state_probability)
  paternal_child <- .partial_pc_resolved(
    shared_parent = sire_margin,
    unrelated_parent = prior,
    transmission = transmission,
    shared_role = "sire"
  )
  maternal_child <- .partial_pc_resolved(
    shared_parent = dam_margin,
    unrelated_parent = prior,
    transmission = transmission,
    shared_role = "dam"
  )
  paternal_half_sib <- .child_emission_product( # nolint: object_usage_linter. # Cross-file helper.
    paternal_child,
    emission
  )
  maternal_half_sib <- .child_emission_product( # nolint: object_usage_linter. # Cross-file helper.
    maternal_child,
    emission
  )
  informative <- has_evidence && any(
    abs(predictive - background_obs) > 64 * .Machine$double.eps
  )
  relationship_informative <- has_evidence && any(
    abs(predictive - paternal_half_sib) > 64 * .Machine$double.eps |
      abs(predictive - maternal_half_sib) > 64 * .Machine$double.eps
  )
  list(
    predictive = predictive,
    paternal_half_sib = paternal_half_sib,
    maternal_half_sib = maternal_half_sib,
    informative = informative,
    relationship_informative = relationship_informative,
    log_state = log_state,
    record_log_bf = normalizer - evidence$log_background
  )
}

# The static part of one family's one-marker state (design 10.5.8.2): the prior
# grid, the parent emission sweeps, the background count and the evidence flag.
# It reads the parent record only through `.parent_observation()`.
.family_marker_base <- function(parent, marker, prior, emission,
                                     background_obs) {
  log_state <- outer(log(prior), log(prior), "+")
  log_background <- 0
  has_evidence <- FALSE
  if (!is.null(parent)) {
    sire_observed <- .parent_observation(parent, "sire", marker)
    dam_observed <- .parent_observation(parent, "dam", marker)
    if (!is.na(sire_observed)) {
      log_state <- sweep(log_state, 1L, log(emission[, sire_observed + 1L]), "+")
      log_background <- log_background + log(background_obs[[sire_observed + 1L]])
      has_evidence <- TRUE
    }
    if (!is.na(dam_observed)) {
      log_state <- sweep(log_state, 2L, log(emission[, dam_observed + 1L]), "+")
      log_background <- log_background + log(background_obs[[dam_observed + 1L]])
      has_evidence <- TRUE
    }
  }
  list(
    log_state = log_state,
    log_background = log_background,
    has_evidence = has_evidence
  )
}

.family_marker_log_state <- function(parent, family_id, marker, prior,
                                          emission, transmission,
                                          ref_sib_table, ref_sib_geno,
                                          background_obs,
                                          ref_sib_contamination,
                                          base = NULL,
                                          ref_sib_log_probability = NULL,
                                          ref_sib_index = NULL) {
  if (is.null(base)) {
    base <- .family_marker_base(
      parent, marker, prior, emission, background_obs
    )
  }
  log_state <- base$log_state
  log_background <- base$log_background
  has_evidence <- base$has_evidence
  # The build loop knows the family's reference-sibling rows before it walks the markers
  # and passes them in; every other caller leaves this `NULL` and gets the
  # lookup it has always run.
  if (is.null(ref_sib_index)) {
    ref_sib_index <- which(ref_sib_table$family_id == family_id)
  }
  for (ref_sib in ref_sib_index) {
    observed <- ref_sib_geno[ref_sib, marker]
    weight <- ref_sib_table$weight[[ref_sib]]
    if (is.na(observed) || weight == 0) {
      next
    }
    ref_sib_log <- if (is.null(ref_sib_log_probability)) {
      family_prob <- .offspring_obs_prob(transmission, emission, observed)
      robust_prob <- (1 - ref_sib_contamination) * family_prob +
        ref_sib_contamination * background_obs[[observed + 1L]]
      log(robust_prob)
    } else {
      ref_sib_log_probability[observed + 1L, , ]
    }
    log_state <- log_state + weight * ref_sib_log
    log_background <- log_background + weight * log(background_obs[[observed + 1L]])
    has_evidence <- TRUE
  }
  list(
    log_state = log_state,
    has_evidence = has_evidence,
    log_background = log_background
  )
}
