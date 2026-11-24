# ============================================================================
# predictive_likelihood.R — Unified family posterior-predictive likelihood
# ============================================================================

# The scoring backend forks HERE, and the two arms never meet again (design
# section 10.5.3). `n_cores` reaches the row split of `.score_tests()` on
# the pure-R arm only; the whole-matrix compiled arm computes every row in one
# C++ call and does not enter that function at all, so on an installation with
# the compiled kernel and the default `backend = "auto"` this stage runs in one
# lane no matter what `n_cores` says. Passing the argument is still accepted on
# that arm -- it is a stage that does not split, not an error.
.family_predictive_scores <- function(genotype, parents = NULL, ref_sibs = NULL,
                                           test_ids, error_rate = 0.001,
                                           population_af = NULL,
                                           ref_sib_contamination = 0.01,
                                           backend = c("auto", "R", "cpp"),
                                           return_model = FALSE,
                                           n_cores = 1L,
                                           request_conflict_probability = FALSE) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "posterior-predictive")
  compiled_available <- .native_kernel_available(
    "family_predictive_scores_cpp", backend, "posterior-predictive"
  )
  if (backend == "cpp" && !compiled_available) {
    cli::cli_abort("The compiled posterior-predictive backend is not available in this installation.")
  }
  if (backend == "cpp" || (backend == "auto" && compiled_available)) {
    return(.predictive_scores_cpp(
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      ref_sib_contamination = ref_sib_contamination,
      return_model = return_model,
      request_conflict_probability = request_conflict_probability
    ))
  }

  .predictive_scores_r(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    ref_sib_contamination = ref_sib_contamination,
    return_model = return_model,
    n_cores = n_cores,
    request_conflict_probability = request_conflict_probability
  )
}

.predictive_scores_r <- function(genotype, parents = NULL, ref_sibs = NULL,
                                      test_ids, error_rate = 0.001,
                                      population_af = NULL,
                                      ref_sib_contamination = 0.01,
                                      return_model = FALSE,
                                      n_cores = 1L,
                                      request_conflict_probability = FALSE) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_character(test_ids, min.len = 1, any.missing = FALSE, unique = TRUE)
  checkmate::assert_number(ref_sib_contamination, lower = 0, upper = 1)

  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }

  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  if (nrow(ref_sib_table) > 0) {
    ref_sib_table <- .prepare_ref_sibs(ref_sibs, genotype)
    .validate_ref_sib_weights(ref_sib_table$weight)
  }

  mode_table <- sibswift_detect_mode(genotype = genotype, parents = parents, ref_sibs = ref_sibs)
  mode_table <- mode_table[mode_table$mode != "unsupported", , drop = FALSE]
  family_ids <- mode_table$family_id
  if (length(family_ids) == 0) {
    cli::cli_abort("At least one supported family evidence source is required.")
  }

  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  background <- .prepare_background(genotype, test_ids, population_af)
  population_af <- background$population_af

  model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = return_model,
    return_conflict_probability = request_conflict_probability
  )
  # The model above is built once in the main process and reaches every worker
  # whole and read-only; only the test individuals are split (design §10.5.3:
  # "split individuals, never the model"). No worker rebuilds it, so no number
  # of lanes pays the assembly cost again, and background frequencies and the
  # model are not re-estimated in any lane.
  scored <- .score_tests(
    test_genotype = genotype[test_ids, , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative,
    n_cores = n_cores
  )
  alternative <- .relationship_alternative(
    full_sib_loglik = scored$predictive_loglik,
    paternal_half_sib_loglik = scored$paternal_half_sib_loglik,
    maternal_half_sib_loglik = scored$maternal_half_sib_loglik,
    unknown_loglik = scored$background_loglik
  )

  out <- list(
    log_bf_matrix = scored$log_bf,
    predictive_loglik_matrix = scored$predictive_loglik,
    paternal_half_sib_loglik_matrix = scored$paternal_half_sib_loglik,
    maternal_half_sib_loglik_matrix = scored$maternal_half_sib_loglik,
    relation_gap_matrix = alternative$relation_gap,
    relationship_alternative_loglik = alternative$alternative_loglik,
    top_alternative_relationship = alternative$relationship,
    top_alternative_family = alternative$family_id,
    background_loglik = scored$background_loglik,
    effective_marker_count = scored$effective,
    relationship_effective_marker_count = scored$relationship_effective,
    informative_marker = model$informative,
    relationship_informative_marker = model$relationship_informative,
    mode_table = mode_table,
    parent_support = stats::setNames(mode_table$n_known_parents, family_ids),
    ref_sib_support = stats::setNames(mode_table$n_ref_sibs, family_ids),
    record_log_bf = model$record_log_bf,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    background_metadata = list(
      frequency_source = background$frequency_source,
      sample_ids = background$sample_ids,
      marker_ids = colnames(genotype)
    ),
    backend_used = "R"
  )
  # Attach conditionally: a list constructor keeps the name of a NULL element,
  # which would make the R path carry `conflict_probability` even when the
  # caller did not ask for it and break the field-for-field agreement with the
  # compiled path.
  out <- .ec_probability_attach(out, model$conflict_probability)
  if (return_model) {
    out$joint_model <- model
  }
  .filter_family_scores(out)
}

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
  # `sibswift_check_references()` call (design 10.5.8.2). Every other caller
  # leaves it `NULL` and runs the expression this function has always run.
  #
  # A partial ref_check build (design 10.5.8.3) asks for a subset of the
  # families but reads the container laid out along the full family axis; it
  # passes that axis and the subset's positions in it. Both arguments default
  # to `NULL`, which keeps every caller outside the reference check path on the
  # original expression.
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
  # are all decided here. By default the original R path is used; `active` is
  # then FALSE, and every per-marker branch below takes the original branch,
  # with the formula and order unchanged.
  h3 <- .h3_begin(
    parent_entries = parent_entries,
    family_ids = family_ids,
    n_marker = n_marker,
    ref_sib_geno = ref_sib_geno,
    ref_sib_table = ref_sib_table,
    ref_sib_index_by_family = ref_sib_index_by_family,
    reuse_family = if (cache_active) base_plan$reuse_family else NULL,
    cache_active = cache_active,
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
  # The two `matprod` rechecks have already recorded their reasons in
  # `.h3_block()`; this only adds, while the handle is still active, the
  # reason the kernel itself declined (floating-point readings changed between
  # the R read and the C entry, or an observation fell outside the supported
  # range).
  if (is.null(block) && isTRUE(h3$active)) {
    .h3_fall_back(
      h3,
      paste(
        "the kernel declined a marker because the floating-point control",
        "state changed between the R reading and the C entry, or an",
        "observation is outside the supported range"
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
  predictive <- as.numeric(child_probability %*% emission)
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
  paternal_half_sib <- as.numeric(paternal_child %*% emission)
  maternal_half_sib <- as.numeric(maternal_child %*% emission)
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

# `shared_role` is checked here, once, for every caller that carries a role
# from outside the package. The family model passes the literals `"sire"` and
# `"dam"` and enters through the resolved half directly: a literal cannot match
# differently from the way `match.arg()` would resolve it, so the check is the
# same check and the arithmetic is the same arithmetic.
.partial_pc_probability <- function(shared_parent,
                                         unrelated_parent,
                                         transmission,
                                         shared_role) {
  shared_role <- match.arg(shared_role, c("sire", "dam"))
  .partial_pc_resolved(
    shared_parent = shared_parent,
    unrelated_parent = unrelated_parent,
    transmission = transmission,
    shared_role = shared_role
  )
}

# The body that does the arithmetic, for a role that has already been resolved.
# Only the two literals `"sire"` and `"dam"` are legal here. Any role that comes
# from outside the package has to enter through `.partial_pc_probability()`
# above, which is where `match.arg()` runs; the family model is the only caller
# that reaches this half directly, and it passes the literals.
.partial_pc_resolved <- function(shared_parent,
                                      unrelated_parent,
                                      transmission,
                                      shared_role) {
  state_probability <- if (shared_role == "sire") {
    outer(shared_parent, unrelated_parent)
  } else {
    outer(unrelated_parent, shared_parent)
  }
  vapply(seq_len(3L), function(genotype) {
    sum(state_probability * transmission[, , genotype])
  }, numeric(1))
}

# Conditional genotype transitions for IBD0, IBD1 and IBD2, respectively.
.relative_transition <- function(population_af, ibd) {
  prior <- .hwe_probs(population_af)
  shared <- vapply(0:2, function(genotype) {
    gamete <- genotype / 2
    c(
      (1 - gamete) * (1 - population_af),
      gamete * (1 - population_af) + (1 - gamete) * population_af,
      gamete * population_af
    )
  }, numeric(3))
  ibd[[1L]] * matrix(prior, 3L, 3L, byrow = TRUE) +
    ibd[[2L]] * t(shared) + ibd[[3L]] * diag(3L)
}

.relative_parent_model <- function(population_af, error_rate) {
  n_marker <- length(population_af)
  error_rate <- rep(error_rate, length.out = n_marker)
  gamete <- matrix(0, 4L, n_marker)
  relative_gamete <- array(0, c(4L, n_marker, 2L))
  for (marker in seq_len(n_marker)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    posterior <- sweep(emission, 1L, prior, "*")
    posterior <- sweep(posterior, 2L, colSums(posterior), "/")
    gamete[1:3, marker] <- as.numeric(c(0, 0.5, 1) %*% posterior)
    gamete[4L, marker] <- population_af[[marker]]
    for (relationship in 1:2) {
      ibd <- if (relationship == 1L) c(0, 1, 0) else c(0.5, 0.5, 0)
      transition <- .relative_transition(population_af[[marker]], ibd)
      relative_gamete[1:3, marker, relationship] <-
        as.numeric(c(0, 0.5, 1) %*% t(transition) %*% posterior)
      relative_gamete[4L, marker, relationship] <- population_af[[marker]]
    }
  }
  list(
    gamete = gamete,
    relative_gamete = relative_gamete,
    population_af = population_af,
    error_rate = error_rate
  )
}

.relative_pair_loglik <- function(sire, dam, test_genotype, model) {
  if (.score_backend("relative_pair_loglik_cpp") == "cpp") {
    return(.relative_pair_loglik_cpp(sire, dam, test_genotype, model))
  }
  .relative_pair_loglik_r(sire, dam, test_genotype, model)
}

.relative_pair_loglik_r <- function(sire, dam, test_genotype, model) {
  marker <- seq_len(ncol(test_genotype))
  sire_index <- ifelse(is.na(sire), 4L, sire + 1L)
  dam_index <- ifelse(is.na(dam), 4L, dam + 1L)
  sire_gamete <- model$gamete[cbind(sire_index, marker)]
  dam_gamete <- model$gamete[cbind(dam_index, marker)]
  # For one offspring, transmission depends only on the parental mean gamete:
  # PO and FS both give r = k2 + k1/2 = 1/2; avuncular/GP give r = 1/4.
  relationships <- c(
    DAM_ONLY = 0L, SIRE_RELATIVE_PO_FS = 1L, SIRE_RELATIVE_SECOND_DEGREE = 2L,
    SIRE_ONLY = 0L, DAM_RELATIVE_PO_FS = 1L, DAM_RELATIVE_SECOND_DEGREE = 2L
  )
  out <- matrix(
    NA_real_, nrow(test_genotype), length(relationships),
    dimnames = list(rownames(test_genotype), names(relationships))
  )
  n_test <- nrow(test_genotype)
  n_marker <- length(marker)
  observed <- !is.na(test_genotype)
  observed_count <- rowSums(observed)
  genotype_index <- test_genotype + 1L
  genotype_index[!observed] <- 1L
  index <- cbind(
    rep(marker, each = n_test),
    as.vector(genotype_index)
  )
  for (alternative in seq_along(relationships)) {
    type <- relationships[[alternative]]
    relative_gamete <- if (type == 0L) {
      NULL
    } else {
      matrix(model$relative_gamete[, , type], 4L, length(marker))
    }
    sire_probability <- if (alternative == 1L) {
      model$population_af
    } else if (alternative <= 3L) {
      relative_gamete[cbind(sire_index, marker)]
    } else {
      sire_gamete
    }
    dam_probability <- if (alternative == 4L) {
      model$population_af
    } else if (alternative > 4L) {
      relative_gamete[cbind(dam_index, marker)]
    } else {
      dam_gamete
    }
    probability <- cbind(
      (1 - sire_probability) * (1 - dam_probability),
      sire_probability * (1 - dam_probability) + (1 - sire_probability) * dam_probability,
      sire_probability * dam_probability
    )
    probability <- model$error_rate / 2 + (1 - 1.5 * model$error_rate) * probability
    log_values <- log(probability)[index]
    dim(log_values) <- c(n_test, n_marker)
    log_values[!observed] <- 0
    out[, alternative] <- rowSums(log_values)
    out[observed_count == 0L, alternative] <- NA_real_
  }
  out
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

# Per-individual scoring (design §10.5.3). Individuals are independent of one
# another, so the unit of division is the **test individual**: contiguous
# segments are cut with `parallel::splitIndices`, each worker gets one call per
# segment, and the main process reassembles by **original position**. The
# family-side log tables (family × marker × genotype), background frequencies,
# and evidence mask are whole read-only inputs; workers neither rebuild nor
# re-estimate them and write only their own rows — no number of lanes pays the
# assembly cost again.
#
# Backend selection is decided **once in the main process**: compiled-kernel
# availability, and the whole-mask property "fall back to pure R when the
# evidence mask contains NA" (it is not a property of particular rows). This
# decision sitting **outside** `if (length(scored))` is itself invariant:
# `backend = "cpp"` means "the compiled kernel must be used, error if not", and
# it does not depend on whether this call has any scorable individual; moving
# it inside the branch would make "no kernel + every individual all-missing"
# return all NA quietly instead of raising an error. Workers receive the
# already-decided value and do not decide again in each child process: PSOCK
# workers do not inherit the caller's `options()` (step ⑤), so deciding again
# there would diverge from the selection rule above.
.score_tests <- function(test_genotype, predictive_obs,
                              paternal_half_sib_obs,
                              maternal_half_sib_obs, background_obs,
                              informative, relationship_informative,
                              n_cores = 1L) {
  # Nested parallelism is forbidden by the same rule as the other parallel
  # entry points (design §10.5.5 item 6): requesting multiple lanes inside a
  # worker always raises an error, and this question comes **first** — placed
  # after the "how many test individuals" check below it would become a rule
  # that depends on the input: allowed with one test individual, refused with
  # two. `n_cores = 1L` is how the package itself pins inner calls, and it
  # still works inside a worker.
  .parallel_guard(n_cores, ".score_tests()")
  n_test <- nrow(test_genotype)
  score_backend <- .score_backend("score_tests_block_cpp")
  if (score_backend == "cpp" &&
    (anyNA(informative) || anyNA(relationship_informative))) {
    score_backend <- "R"
  }

  if (n_cores > 1L && n_test > 1L) {
    blocks <- parallel::splitIndices(n_test, min(as.integer(n_cores), n_test))
    if (length(blocks) > 1L) {
      pieces <- .parallel_map_blocks(blocks, function(rows) {
        .score_tests_piece(
          rows = rows,
          test_genotype = test_genotype,
          predictive_obs = predictive_obs,
          paternal_half_sib_obs = paternal_half_sib_obs,
          maternal_half_sib_obs = maternal_half_sib_obs,
          background_obs = background_obs,
          informative = informative,
          relationship_informative = relationship_informative,
          score_backend = score_backend
        )
      }, n_cores)
      return(.merge_score_tests(
        pieces = pieces,
        test_ids = rownames(test_genotype),
        family_ids = dimnames(predictive_obs)[[1L]]
      ))
    }
  }

  # One lane (and the single-test-individual case) runs **exactly the same**
  # code as the blocked path, with `rows` taking the full set: serial and
  # parallel share one implementation instead of two, so there is no second
  # path for the numbers to diverge along.
  .score_tests_piece(
    rows = seq_len(n_test),
    test_genotype = test_genotype,
    predictive_obs = predictive_obs,
    paternal_half_sib_obs = paternal_half_sib_obs,
    maternal_half_sib_obs = maternal_half_sib_obs,
    background_obs = background_obs,
    informative = informative,
    relationship_informative = relationship_informative,
    score_backend = score_backend
  )
}

# The six tables and the background log likelihood for one segment of test
# individuals (`rows` are this segment's **global row numbers** in
# `test_genotype`). The division decides only which rows arrive here;
# everything within the rows — marker order, summation order, family blocking
# — is unchanged word for word.
.score_tests_piece <- function(rows, test_genotype, predictive_obs,
                                    paternal_half_sib_obs,
                                    maternal_half_sib_obs, background_obs,
                                    informative, relationship_informative,
                                    score_backend) {
  test_ids <- rownames(test_genotype)[rows]
  family_ids <- dimnames(predictive_obs)[[1L]]
  n_test <- length(rows)
  n_family <- length(family_ids)
  n_marker <- dim(predictive_obs)[2L]
  log_bf <- matrix(0, n_test, n_family, dimnames = list(test_ids, family_ids))
  predictive_loglik <- log_bf
  paternal_half_sib_loglik <- log_bf
  maternal_half_sib_loglik <- log_bf
  effective <- matrix(0L, n_test, n_family, dimnames = list(test_ids, family_ids))
  relationship_effective <- effective
  background_loglik <- stats::setNames(numeric(n_test), test_ids)

  # Each individual's observed markers and background log probability. The
  # background term is family-independent and is computed once here; an
  # all-missing individual is decided here too — all five output columns are
  # set to NA and it takes no further part.
  observed_rows <- vector("list", n_test)
  empty <- logical(n_test)
  n_background <- nrow(background_obs)
  for (individual in seq_len(n_test)) {
    row <- test_genotype[rows[[individual]], ]
    # `which()` carries marker names, but markers / genotype / log_background
    # are used afterwards only for indexing and summation, so names riding
    # along just waste memory (about 3 × marker count pointers per individual);
    # they are dropped at the source. Measured: this step has no discernible
    # effect on runtime (the difference is in the noise).
    markers <- unname(which(!is.na(row)))
    if (length(markers) == 0L) {
      empty[individual] <- TRUE
      next
    }
    # In column-major order the linear position of element (marker i, genotype
    # j) is `i + (j-1) * nrow`, so use linear indexing directly instead of
    # letting `cbind()` build a two-column index. Measured at production
    # dimensions (1,100 markers): this expression takes 13.5 µs per call and
    # the `cbind()` version 17.0 µs — the difference comes from cbind building
    # the index matrix itself and is **unrelated to names**: with both inputs
    # passed through `unname()` it is still 18.5 µs, in the noise. Across all
    # new individuals this saves about 3.5 ms, negligible against the scoring
    # inner loop, so it is only a convenience here; the main cost is in the
    # blocked loop below.
    log_background <- log(background_obs[markers + row[markers] * n_background])
    background_loglik[[individual]] <- sum(log_background)
    observed_rows[[individual]] <- list(
      markers = markers,
      genotype = row[markers] + 1L,
      log_background = log_background
    )
  }
  if (any(empty)) {
    log_bf[empty, ] <- NA_real_
    predictive_loglik[empty, ] <- NA_real_
    paternal_half_sib_loglik[empty, ] <- NA_real_
    maternal_half_sib_loglik[empty, ] <- NA_real_
    background_loglik[empty] <- NA_real_
  }
  scored <- which(!empty)

  # `score_backend` is decided by the caller in the main process and passed in
  # (see `.score_tests()`).
  if (length(scored)) {
    # Family blocking. The block size bounds the number of elements in the
    # block's log table (`block × markers × 3`) and **changes no value**; the
    # whole block is logged once and each individual then only takes a column
    # subset and sums — when called repeatedly, `log()` is one of the main
    # costs here.
    family_block <- max(1L, min(n_family, as.integer(2^20 / max(1L, n_marker))))
    # The switch between the compiled kernel and the pure-R reference (see
    # R/compiled_kernels.R). The pure-R branch is **kept in full**, both as the
    # fallback and as the truth oracle for the compiled kernel. The kernel
    # relies on the invariant "the evidence mask contains no NA": the kernel
    # tests `ci[f] != 0`, and the integer value of `NA_LOGICAL` is nonzero, so
    # it would count as "evidence"; on the R side `as.integer(rowSums(x))`
    # gives **NA** for a row containing NA. That is a **silent numerical
    # divergence** (the kernel counts one extra) with no error on either side —
    # NA in a logical subscript is skipped in R, unlike integer subscripts,
    # which raise "NAs are not allowed". So fall back to pure R when NA is
    # present; the caller decides that on the whole mask and passes it in as
    # `score_backend`, and this code only follows the backend it was given.
    if (score_backend == "cpp") {
      # The three per-individual lists do not change across the block loop, so
      # they are built once outside it.
      observed_scored <- observed_rows[scored]
      markers_list <- lapply(observed_scored, `[[`, "markers")
      genotype_list <- lapply(observed_scored, `[[`, "genotype")
      log_background_list <- lapply(observed_scored, `[[`, "log_background")
    }
    for (start in seq.int(1L, n_family, by = family_block)) {
      families <- seq.int(start, min(start + family_block - 1L, n_family))
      size <- length(families)
      log_predictive <- log(predictive_obs[families, , , drop = FALSE])
      log_paternal <- log(paternal_half_sib_obs[families, , , drop = FALSE])
      log_maternal <- log(maternal_half_sib_obs[families, , , drop = FALSE])
      # Change only `dim`, never reorder content: the flat order of the
      # three-dimensional table (family, marker, genotype) is
      # `family + size * ((marker - 1) + n_marker * (geno - 1))`, so reading it
      # as a (size, 3 * n_marker) matrix makes column
      # `(marker - 1) + n_marker * (geno - 1) + 1` exactly the whole column for
      # (marker, genotype).
      #
      # An individual then needs one **matrix column subset**: a column subset
      # copies whole columns at the C level, with no need to build a linear
      # index of length `size * marker_count` in R and then gather with it.
      # That index is pure R overhead; at production dimensions (size = 928,
      # marker_count ≈ 1108, that is 1.02e6 elements) it measured 17.2 ms per
      # individual, while gather + matrix + rowSums together took only 4.8 ms —
      # building the index was always the bulk of the inner loop. With the
      # column subset, the same individual went from 38.3 ms to 19.0 ms.
      dim(log_predictive) <- c(size, 3L * n_marker)
      dim(log_paternal) <- c(size, 3L * n_marker)
      dim(log_maternal) <- c(size, 3L * n_marker)
      informative_block_all <- informative[families, , drop = FALSE]
      relationship_block_all <- relationship_informative[families, , drop = FALSE]
      if (score_backend == "cpp") {
        block_scores <- .score_tests_block_cpp(
          log_predictive, log_paternal, log_maternal,
          informative_block_all, relationship_block_all,
          markers_list, genotype_list, log_background_list, n_marker
        )
        # One matrix subassignment instead of six row assignments per
        # individual. R's `m[rows, cols] <- mat` fills in column-major order,
        # matching the kernel output's (n_scored, size) layout; the order of
        # `scored` and `families` is the row and column order.
        predictive_loglik[scored, families] <- block_scores$predictive_loglik
        paternal_half_sib_loglik[scored, families] <-
          block_scores$paternal_half_sib_loglik
        maternal_half_sib_loglik[scored, families] <-
          block_scores$maternal_half_sib_loglik
        log_bf[scored, families] <- block_scores$log_bf
        effective[scored, families] <- block_scores$effective
        relationship_effective[scored, families] <-
          block_scores$relationship_effective
        next
      }
      for (individual in scored) {
        item <- observed_rows[[individual]]
        markers <- item$markers
        # The position of each (marker, geno) pair on the flattened column
        # axis; its length is marker_count.
        cols <- markers + n_marker * (item$genotype - 1L)
        log_probability <- log_predictive[, cols, drop = FALSE]
        predictive_loglik[individual, families] <- rowSums(log_probability)
        paternal_half_sib_loglik[individual, families] <- rowSums(
          log_paternal[, cols, drop = FALSE]
        )
        maternal_half_sib_loglik[individual, families] <- rowSums(
          log_maternal[, cols, drop = FALSE]
        )
        informative_block <- informative_block_all[, markers, drop = FALSE]
        # This row's sum is needed again below when deciding "no informative
        # marker", so compute it once and keep it. Equivalence:
        # `informative_block` is a logical matrix, `rowSums` is non-negative and
        # always an integer count, and `as.integer()` is lossless, so
        # `as.integer(rowSums(x)) == 0L` and `rowSums(x) == 0L` are bitwise
        # identical (both true and both false for the same x).
        n_informative <- rowSums(informative_block)
        effective[individual, families] <- as.integer(n_informative)
        relationship_effective[individual, families] <- as.integer(rowSums(
          relationship_block_all[, markers, drop = FALSE]
        ))
        # Non-evidence markers are explicitly written as 0 rather than
        # multiplied by a 0/1 mask: mask multiplication would carry NaN at
        # excluded positions into the sum. Adding 0 is exact, so this is
        # bitwise identical to "sum only the evidence markers".
        log_ratio <- log_probability - rep(item$log_background, each = size)
        log_ratio[!informative_block] <- 0
        evidence <- rowSums(log_ratio)
        evidence[n_informative == 0L] <- 0
        log_bf[individual, families] <- evidence
      }
    }
  }
  list(
    log_bf = log_bf,
    predictive_loglik = predictive_loglik,
    paternal_half_sib_loglik = paternal_half_sib_loglik,
    maternal_half_sib_loglik = maternal_half_sib_loglik,
    effective = effective,
    relationship_effective = relationship_effective,
    background_loglik = background_loglik
  )
}

# Reassemble the pieces by **original position** (design §10.5.5 item 2).
# Validate first, write second: pieces land one segment after another in
# order, and each piece's row names must equal word for word the `test_ids`
# segment it should occupy, its column names must equal `family_ids` word for
# word, and its types must match the serial output; row count and coverage
# together must equal exactly all test individuals, and one extra row, one
# missing row, a misplaced piece, or a duplicate raises an error here at once.
#
# No padding, no reordering, no dropping a piece: a misplaced row would
# silently score the wrong individuals — exactly the class of change this
# feature promises will not happen — so failing the whole call is preferable.
# The validation a scoring block must pass before any of its values are read.
# Split one check per helper so each failure names the block it came from, and
# so the merge loop below stays a loop over writes rather than over tests.
.score_piece_names <- function(piece, position, n_pieces, matrices) {
  if (!is.list(piece) || !all(matrices %in% names(piece)) ||
    !("background_loglik" %in% names(piece))) {
    cli::cli_abort(c(
      "Scoring block {position} of {n_pieces} came back malformed.",
      "x" = "The merge is positional; a block missing one of its six matrices is refused.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  invisible(piece)
}

.score_piece_rows <- function(piece, position, n_pieces, at, n_test) {
  rows <- nrow(piece$log_bf)
  if (rows < 1L || at + rows > n_test) {
    cli::cli_abort(c(
      paste(
        "Scoring block {position} of {n_pieces} has {rows} row{?s} at",
        "position {at + 1L}, past the {n_test} test individual{?s}."
      ),
      "x" = paste(
        "Blocks are merged by original position, so the total must be exactly",
        "the scored individuals."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  rows
}

.score_piece_matrices <- function(piece, position, n_pieces, at, rows, span,
                                       test_ids, family_ids, matrices,
                                       integer_matrices) {
  for (name in matrices) {
    x <- piece[[name]]
    if (!is.matrix(x) ||
      !identical(rownames(x), test_ids[span]) ||
      !identical(colnames(x), family_ids) ||
      !identical(typeof(x), if (name %in% integer_matrices) "integer" else "double")) {
      cli::cli_abort(c(
        "Scoring block {position} of {n_pieces} does not line up on {.field {name}}.",
        "x" = paste(
          "Its rows must be test individuals {at + 1L}-{at + rows}, in that order,",
          "with column names and type as in the serial path."
        ),
        "i" = "The call aborts rather than returning mislabelled rows."
      ))
    }
  }
  invisible(piece)
}

.score_piece_background <- function(piece, position, n_pieces, at, rows,
                                         span, test_ids) {
  background <- piece$background_loglik
  if (!is.double(background) || !identical(names(background), test_ids[span])) {
    cli::cli_abort(c(
      "Scoring block {position} of {n_pieces} does not line up on {.field background_loglik}.",
      "x" = "Its names must be test individuals {at + 1L}-{at + rows}, in that order.",
      "i" = "The call aborts rather than returning mislabelled rows."
    ))
  }
  background
}

.merge_score_tests <- function(pieces, test_ids, family_ids) {
  n_test <- length(test_ids)
  n_family <- length(family_ids)
  n_pieces <- length(pieces)
  matrices <- c(
    "log_bf", "predictive_loglik", "paternal_half_sib_loglik",
    "maternal_half_sib_loglik", "effective", "relationship_effective"
  )
  integer_matrices <- c("effective", "relationship_effective")

  log_bf <- matrix(0, n_test, n_family, dimnames = list(test_ids, family_ids))
  out <- list(
    log_bf = log_bf,
    predictive_loglik = log_bf,
    paternal_half_sib_loglik = log_bf,
    maternal_half_sib_loglik = log_bf,
    effective = matrix(0L, n_test, n_family, dimnames = list(test_ids, family_ids)),
    relationship_effective = NULL,
    background_loglik = stats::setNames(numeric(n_test), test_ids)
  )
  out$relationship_effective <- out$effective

  at <- 0L
  for (position in seq_len(n_pieces)) {
    piece <- pieces[[position]]
    .score_piece_names(piece, position, n_pieces, matrices)
    rows <- .score_piece_rows(piece, position, n_pieces, at, n_test)
    span <- at + seq_len(rows)
    .score_piece_matrices(
      piece, position, n_pieces, at, rows, span,
      test_ids, family_ids, matrices, integer_matrices
    )
    out$background_loglik[span] <-
      .score_piece_background(piece, position, n_pieces, at, rows, span, test_ids)
    for (name in matrices) {
      out[[name]][span, ] <- piece[[name]]
    }
    at <- at + rows
  }
  if (at != n_test) {
    cli::cli_abort(c(
      "The scoring blocks cover {at} of {n_test} test individual{?s}.",
      "x" = "A gap means some individuals were never scored; a duplicate means some were scored twice.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  out
}

.relationship_alternative <- function(full_sib_loglik,
                                           paternal_half_sib_loglik,
                                           maternal_half_sib_loglik,
                                           unknown_loglik) {
  test_ids <- rownames(full_sib_loglik)
  family_ids <- colnames(full_sib_loglik)
  n_test <- nrow(full_sib_loglik)
  alternative_loglik <- stats::setNames(rep(NA_real_, n_test), test_ids)
  relationship <- stats::setNames(rep(NA_character_, n_test), test_ids)
  family_id <- stats::setNames(rep(NA_character_, n_test), test_ids)

  for (individual in seq_len(n_test)) {
    candidate <- c(
      paternal_half_sib_loglik[individual, ],
      maternal_half_sib_loglik[individual, ],
      unknown_loglik[[individual]]
    )
    if (all(is.na(candidate))) {
      next
    }
    candidate[is.na(candidate)] <- -Inf
    maximum <- max(candidate)
    winner <- if (is.finite(maximum)) {
      tolerance <- 128 * .Machine$double.eps * max(1, abs(maximum))
      which(candidate >= maximum - tolerance)[[1L]]
    } else {
      which(candidate == maximum)[[1L]]
    }
    alternative_loglik[[individual]] <- candidate[[winner]]
    if (winner <= length(family_ids)) {
      relationship[[individual]] <- "PHS"
      family_id[[individual]] <- family_ids[[winner]]
    } else if (winner <= 2L * length(family_ids)) {
      relationship[[individual]] <- "MHS"
      family_id[[individual]] <- family_ids[[winner - length(family_ids)]]
    } else {
      relationship[[individual]] <- "U"
    }
  }

  list(
    relation_gap = sweep(full_sib_loglik, 1L, alternative_loglik, "-"),
    alternative_loglik = alternative_loglik,
    relationship = relationship,
    family_id = family_id
  )
}

.relationship_topology <- function(family_ids, mode_table, parent_entries,
                                        mating_system) {
  sire_id <- vapply(family_ids, function(family_id) {
    entry <- parent_entries[[family_id]]
    if (is.null(entry) || !.has_id(entry$sire_id)) {
      return(NA_character_)
    }
    entry$sire_id
  }, character(1))
  dam_id <- vapply(family_ids, function(family_id) {
    entry <- parent_entries[[family_id]]
    if (is.null(entry) || !.has_id(entry$dam_id)) {
      return(NA_character_)
    }
    entry$dam_id
  }, character(1))
  share_sire <- outer(
    sire_id, sire_id,
    FUN = function(left, right) !is.na(left) & !is.na(right) & left == right
  )
  share_dam <- outer(
    dam_id, dam_id,
    FUN = function(left, right) !is.na(left) & !is.na(right) & left == right
  )
  diag(share_sire) <- FALSE
  diag(share_dam) <- FALSE
  dimnames(share_sire) <- list(family_ids, family_ids)
  dimnames(share_dam) <- list(family_ids, family_ids)

  mode_row <- mode_table[match(family_ids, mode_table$family_id), , drop = FALSE]
  # Two readings of "one known parent". The relation gate asks about the model
  # structure, so it counts a single parent with no offspring reference sibling as well
  # (design 4.6.3 / 4.9): the full-sib likelihood of such a family equals the
  # half-sib likelihood routed through that one parent, so its own half-sib
  # alternative must not be counted as a competing explanation. Parent
  # resolution instead needs an offspring reference sibling to resolve against, so it
  # keeps the stricter reading.
  degenerate_sire <- mode_row$has_sire & !mode_row$has_dam
  degenerate_dam <- !mode_row$has_sire & mode_row$has_dam
  single_sire <- degenerate_sire & mode_row$n_ref_sibs >= 1L
  single_dam <- degenerate_dam & mode_row$n_ref_sibs >= 1L
  degenerate_sire[is.na(degenerate_sire)] <- FALSE
  degenerate_dam[is.na(degenerate_dam)] <- FALSE
  single_sire[is.na(single_sire)] <- FALSE
  single_dam[is.na(single_dam)] <- FALSE
  gate_scope <- ifelse(
    degenerate_sire | degenerate_dam,
    "SINGLE_PARENT_DEGENERATE_EXEMPT",
    "STANDARD"
  )
  gate_scope <- stats::setNames(gate_scope, family_ids)

  allow_sire_reuse <- isTRUE(mating_system$allow_sire_reuse)
  allow_dam_reuse <- isTRUE(mating_system$allow_dam_reuse)
  resolution_parent_id <- rep(NA_character_, length(family_ids))
  resolution_role <- rep(NA_character_, length(family_ids))
  resolvable_sire <- single_sire & allow_sire_reuse & !is.na(sire_id)
  resolvable_dam <- single_dam & allow_dam_reuse & !is.na(dam_id)
  resolution_parent_id[resolvable_sire] <- sire_id[resolvable_sire]
  resolution_role[resolvable_sire] <- "sire"
  resolution_parent_id[resolvable_dam] <- dam_id[resolvable_dam]
  resolution_role[resolvable_dam] <- "dam"
  resolution_parent_id <- stats::setNames(resolution_parent_id, family_ids)
  resolution_role <- stats::setNames(resolution_role, family_ids)
  phs_topo_exempt <- share_sire & allow_sire_reuse
  mhs_topo_exempt <- share_dam & allow_dam_reuse
  phs_excluded <- phs_topo_exempt
  mhs_excluded <- mhs_topo_exempt
  if (any(degenerate_sire)) {
    index <- which(degenerate_sire)
    phs_excluded[cbind(index, index)] <- TRUE
  }
  if (any(degenerate_dam)) {
    index <- which(degenerate_dam)
    mhs_excluded[cbind(index, index)] <- TRUE
  }

  shared_sire_id <- matrix(
    ifelse(share_sire, sire_id[row(share_sire)], NA_character_),
    nrow = length(family_ids),
    dimnames = list(family_ids, family_ids)
  )
  shared_dam_id <- matrix(
    ifelse(share_dam, dam_id[row(share_dam)], NA_character_),
    nrow = length(family_ids),
    dimnames = list(family_ids, family_ids)
  )
  # Transitional convention: other named families' FS likelihoods join the
  # alternative set only when a reuse flag is enabled; under the default
  # FALSE/FALSE they are excluded so the gate keeps the legacy global-max
  # behaviour on cross-family half-sib and unknown alternatives.
  list(
    phs_excluded = phs_excluded,
    mhs_excluded = mhs_excluded,
    phs_topo_exempt = phs_topo_exempt,
    mhs_topo_exempt = mhs_topo_exempt,
    shared_sire_id = shared_sire_id,
    shared_dam_id = shared_dam_id,
    gate_scope = gate_scope,
    resolution_parent_id = resolution_parent_id,
    resolution_role = resolution_role,
    include_named_fs = allow_sire_reuse || allow_dam_reuse
  )
}

.topology_alternative <- function(full_sib_loglik,
                                       paternal_half_sib_loglik,
                                       maternal_half_sib_loglik,
                                       unknown_loglik,
                                       topology) {
  test_ids <- rownames(full_sib_loglik)
  family_ids <- colnames(full_sib_loglik)
  n_test <- nrow(full_sib_loglik)
  n_family <- ncol(full_sib_loglik)
  alternative_loglik <- matrix(
    NA_real_,
    nrow = n_test,
    ncol = n_family,
    dimnames = dimnames(full_sib_loglik)
  )
  relationship <- matrix(
    NA_character_,
    nrow = n_test,
    ncol = n_family,
    dimnames = dimnames(full_sib_loglik)
  )
  alternative_family <- relationship
  shared_parent_annotation <- relationship

  legacy_path <- !topology$include_named_fs &&
    !any(topology$phs_excluded) &&
    !any(topology$mhs_excluded)
  if (legacy_path) {
    legacy <- .relationship_alternative(
      full_sib_loglik = full_sib_loglik,
      paternal_half_sib_loglik = paternal_half_sib_loglik,
      maternal_half_sib_loglik = maternal_half_sib_loglik,
      unknown_loglik = unknown_loglik
    )
    alternative_loglik[] <- rep(
      legacy$alternative_loglik[test_ids],
      times = n_family
    )
    relationship[] <- rep(legacy$relationship[test_ids], times = n_family)
    alternative_family[] <- rep(legacy$family_id[test_ids], times = n_family)
    return(list(
      relation_gap = legacy$relation_gap,
      alternative_loglik = alternative_loglik,
      relationship = relationship,
      family_id = alternative_family,
      shared_parent_annotation = shared_parent_annotation
    ))
  }

  for (family in seq_len(n_family)) {
    phs_keep <- !topology$phs_excluded[, family]
    mhs_keep <- !topology$mhs_excluded[, family]
    candidate <- cbind(
      paternal_half_sib_loglik[, phs_keep, drop = FALSE],
      maternal_half_sib_loglik[, mhs_keep, drop = FALSE],
      unknown_loglik
    )
    candidate_type <- c(
      rep.int("PHS", sum(phs_keep)),
      rep.int("MHS", sum(mhs_keep)),
      "U"
    )
    candidate_family <- c(
      family_ids[phs_keep],
      family_ids[mhs_keep],
      NA_character_
    )
    if (topology$include_named_fs) {
      fs_keep <- rep.int(TRUE, n_family)
      if (!is.null(topology$fs_excluded)) {
        fs_keep <- !topology$fs_excluded[, family]
      }
      fs_keep[[family]] <- FALSE
      candidate <- cbind(
        candidate,
        full_sib_loglik[, fs_keep, drop = FALSE]
      )
      candidate_type <- c(candidate_type, rep.int("FS", sum(fs_keep)))
      candidate_family <- c(candidate_family, family_ids[fs_keep])
    }
    all_missing <- rowSums(!is.na(candidate)) == 0L
    candidate[is.na(candidate)] <- -Inf
    winner <- max.col(candidate, ties.method = "first")
    value <- candidate[cbind(seq_len(n_test), winner)]
    value[all_missing] <- NA_real_
    alternative_loglik[, family] <- value
    relationship[, family] <- candidate_type[winner]
    alternative_family[, family] <- candidate_family[winner]
    relationship[all_missing, family] <- NA_character_
    alternative_family[all_missing, family] <- NA_character_

    phs_exempt <- topology$phs_topo_exempt[, family]
    mhs_exempt <- topology$mhs_topo_exempt[, family]
    if (!any(phs_exempt) && !any(mhs_exempt)) {
      next
    }
    exempt <- cbind(
      paternal_half_sib_loglik[, phs_exempt, drop = FALSE],
      maternal_half_sib_loglik[, mhs_exempt, drop = FALSE]
    )
    exempt_type <- c(
      rep.int("PHS", sum(phs_exempt)),
      rep.int("MHS", sum(mhs_exempt))
    )
    exempt_family <- c(family_ids[phs_exempt], family_ids[mhs_exempt])
    exempt_parent <- c(
      topology$shared_sire_id[phs_exempt, family],
      topology$shared_dam_id[mhs_exempt, family]
    )
    exempt[is.na(exempt)] <- -Inf
    exempt_winner <- max.col(exempt, ties.method = "first")
    exempt_value <- exempt[cbind(seq_len(n_test), exempt_winner)]
    annotate <- !all_missing & exempt_value > value
    if (any(annotate)) {
      shared_role <- ifelse(
        exempt_type[exempt_winner[annotate]] == "PHS",
        "shared_sire",
        "shared_dam"
      )
      shared_parent_annotation[annotate, family] <- paste0(
        exempt_type[exempt_winner[annotate]],
        "@",
        exempt_family[exempt_winner[annotate]],
        ":",
        shared_role,
        "=",
        exempt_parent[exempt_winner[annotate]]
      )
    }
  }

  list(
    relation_gap = full_sib_loglik - alternative_loglik,
    alternative_loglik = alternative_loglik,
    relationship = relationship,
    family_id = alternative_family,
    shared_parent_annotation = shared_parent_annotation
  )
}

.apply_topology_gate <- function(predictive, parents,
                                      mating_system) {
  family_ids <- colnames(predictive$predictive_loglik_matrix)
  parent_entries <- .normalize_parents(parents)
  topology <- .relationship_topology(
    family_ids = family_ids,
    mode_table = predictive$mode_table,
    parent_entries = parent_entries,
    mating_system = mating_system
  )
  alternative <- .topology_alternative(
    full_sib_loglik = predictive$predictive_loglik_matrix,
    paternal_half_sib_loglik = predictive$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = predictive$maternal_half_sib_loglik_matrix,
    unknown_loglik = predictive$background_loglik,
    topology = topology
  )
  predictive$relation_gap_matrix <- alternative$relation_gap
  predictive$relationship_alternative_loglik <- alternative$alternative_loglik
  predictive$top_alternative_relationship <- alternative$relationship
  predictive$top_alternative_family <- alternative$family_id
  predictive$shared_parent_annotation <- alternative$shared_parent_annotation
  predictive$relation_gate_scope <- topology$gate_scope[family_ids]
  predictive$resolution_parent_id <- topology$resolution_parent_id[family_ids]
  predictive$resolution_role <- topology$resolution_role[family_ids]
  predictive
}

.resolution_context <- function(family_ids, parent_entries,
                                     resolution_parent_id, resolution_role,
                                     cross_candidates = NULL,
                                     latent_nodes = NULL,
                                     reference_family_table = NULL,
                                     node_type = NULL) {
  if (is.null(resolution_parent_id) || is.null(resolution_role)) {
    return(NULL)
  }
  sire_id <- stats::setNames(rep(NA_character_, length(family_ids)), family_ids)
  dam_id <- stats::setNames(rep(NA_character_, length(family_ids)), family_ids)
  for (family_id in family_ids) {
    entry <- parent_entries[[family_id]]
    if (is.null(entry)) {
      next
    }
    if (.has_id(entry$sire_id)) {
      sire_id[[family_id]] <- entry$sire_id
    }
    if (.has_id(entry$dam_id)) {
      dam_id[[family_id]] <- entry$dam_id
    }
  }
  if (!is.null(cross_candidates) && nrow(cross_candidates) > 0L) {
    keep <- cross_candidates$proposed_family_id %in% family_ids
    candidates <- cross_candidates[keep, , drop = FALSE]
    sire_id[candidates$proposed_family_id] <- candidates$sire_id
    dam_id[candidates$proposed_family_id] <- candidates$dam_id
  }
  # Latent-parent nodes join the resolution set as competing combinations
  # (design §4.6); as provisional edges they never enter the topology
  # exemption matrices, which are built without them.
  if (!is.null(latent_nodes) && nrow(latent_nodes) > 0L) {
    keep <- latent_nodes$node_id %in% family_ids
    nodes <- latent_nodes[keep, , drop = FALSE]
    is_sire <- nodes$known_role == "sire"
    sire_id[nodes$node_id[is_sire]] <- nodes$known_parent_id[is_sire]
    dam_id[nodes$node_id[!is_sire]] <- nodes$known_parent_id[!is_sire]
  }
  level <- stats::setNames(rep("provisional", length(family_ids)), family_ids)
  if (!is.null(reference_family_table) &&
    "reference_assignment_ready" %in% names(reference_family_table)) {
    ready <- reference_family_table$reference_assignment_ready[
      match(family_ids, reference_family_table$family_id)
    ]
    level[ready %in% TRUE] <- "confirmed"
  }
  if (!is.null(node_type)) {
    resolved_type <- unname(node_type[family_ids])
    level[!is.na(resolved_type) & resolved_type == "new_mating_candidate"] <-
      "candidate"
  }
  list(
    parent_id = resolution_parent_id[family_ids],
    role = resolution_role[family_ids],
    sire_id = sire_id,
    dam_id = dam_id,
    level = level
  )
}

.resolution_gap <- function(f1, rows, predictive, context) {
  parent_id <- unname(context$parent_id[[f1]])
  role <- unname(context$role[[f1]])
  is_sire <- identical(role, "sire")
  hs_label <- if (is_sire) "PHS" else "MHS"
  parent_ids <- if (is_sire) context$sire_id else context$dam_id
  shared <- names(parent_ids)[!is.na(parent_ids) & parent_ids == parent_id]
  others <- setdiff(shared, f1)

  full_sib <- predictive$predictive_loglik_matrix[rows, f1]
  # Design §4.6: ResolutionSet(f1) always contains f1 itself. f1's competing
  # evidence takes only the half-sib columns that pass through P — the FS side
  # is the `full_sib` being tested, and counting it again would use the
  # baseline as a competitor.
  # Self must appear in **every** branch: adding self only when the shared set
  # is empty would, when other shared-parent families exist but are all less
  # similar than self's half sibs, compute the gap from weaker competitors and
  # let through individuals that should have been rejected.
  #
  # The competitor matrix column order is fixed as FS(others) | HS(others) |
  # HS(f1), and both paths share one construction: when `others` is empty the
  # first two blocks have zero columns, the matrix reduces to the single column
  # HS(f1), and `max.col` with `ties.method = "first"` then gives a result
  # identical field by field to the explicit empty-set branch, so no duplicate
  # implementation needs maintaining. HS(f1) takes its column directly from
  # `c(others, f1)` in `hs_part` below, without a separate pre-fetched copy.
  fs_part <- if (length(others)) {
    predictive$predictive_loglik_matrix[rows, others, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = length(rows), ncol = 0L)
  }
  hs_part <- if (is_sire) {
    predictive$paternal_half_sib_loglik_matrix[rows, c(others, f1), drop = FALSE]
  } else {
    predictive$maternal_half_sib_loglik_matrix[rows, c(others, f1), drop = FALSE]
  }
  competitor <- cbind(fs_part, hs_part)
  competitor[is.na(competitor)] <- -Inf

  winner <- max.col(competitor, ties.method = "first")
  best <- competitor[cbind(seq_along(rows), winner)]
  n_other <- length(others)
  # `max(n_other, 1L)` only avoids `%% 0L`; when `others` is empty `is_self` is
  # always true and that index is never used.
  member_index <- (winner - 1L) %% max(n_other, 1L) + 1L
  is_self <- winner > 2L * n_other
  list(
    gap = full_sib - best,
    argmax_member = ifelse(is_self, f1, others[member_index]),
    argmax_hypothesis = ifelse(
      is_self,
      hs_label,
      ifelse(winner <= n_other, "FS", hs_label)
    ),
    members = if (n_other == 0L) f1 else others,
    parent_id = parent_id,
    role = role
  )
}

.relationship_tolerance <- function(full_sib_loglik,
                                         alternative_loglik) {
  alternative_matrix <- matrix(
    alternative_loglik,
    nrow = nrow(full_sib_loglik),
    ncol = ncol(full_sib_loglik),
    dimnames = dimnames(full_sib_loglik)
  )
  tolerance <- 128 * .Machine$double.eps * pmax(
    1,
    abs(full_sib_loglik),
    abs(alternative_matrix),
    na.rm = TRUE
  )
  dim(tolerance) <- dim(full_sib_loglik)
  dimnames(tolerance) <- dimnames(full_sib_loglik)
  tolerance
}

.hwe_probs <- function(allele_frequency) {
  checkmate::assert_number(allele_frequency, lower = 0, upper = 1, finite = TRUE)
  as.vector(.hwe_probs_matrix(allele_frequency))
}

# Single definition of the HWE genotype probabilities; the matrix form keeps
# the per-marker kernels vectorized.
.hwe_probs_matrix <- function(allele_frequency) {
  cbind(
    (1 - allele_frequency)^2,
    2 * allele_frequency * (1 - allele_frequency),
    allele_frequency^2
  )
}

.genotype_emission <- function(error_rate) {
  checkmate::assert_number(error_rate, lower = 0, upper = 1, finite = TRUE)
  if (error_rate >= 1) {
    cli::cli_abort("`error_rate` must be smaller than one.")
  }
  emission <- matrix(error_rate / 2, nrow = 3L, ncol = 3L)
  diag(emission) <- 1 - error_rate
  emission
}

.transmission_array <- function() {
  transmission <- array(0, dim = c(3L, 3L, 3L))
  for (sire in 0:2) {
    for (dam in 0:2) {
      p_sire <- sire / 2
      p_dam <- dam / 2
      transmission[sire + 1L, dam + 1L, ] <- c(
        (1 - p_sire) * (1 - p_dam),
        p_sire * (1 - p_dam) + (1 - p_sire) * p_dam,
        p_sire * p_dam
      )
    }
  }
  transmission
}

.offspring_obs_prob <- function(transmission, emission, observed) {
  probability <- matrix(0, nrow = 3L, ncol = 3L)
  for (sire in seq_len(3L)) {
    for (dam in seq_len(3L)) {
      probability[sire, dam] <- sum(
        transmission[sire, dam, ] * emission[, observed + 1L]
      )
    }
  }
  probability
}

.parent_observation <- function(parent, which, marker_index) {
  genotype <- parent[[paste0(which, "_geno")]]
  if (is.null(genotype) || is.na(genotype[[marker_index]])) {
    return(NA_integer_)
  }
  as.integer(genotype[[marker_index]])
}

.log_sum_exp <- function(log_state, family_id, marker_id) {
  maximum <- max(log_state)
  if (!is.finite(maximum)) {
    cli::cli_abort(c(
      "Family evidence has zero probability under the requested error model.",
      "x" = "Family {.val {family_id}}, marker {.val {marker_id}}.",
      "i" = "Use a non-zero genotyping error rate or inspect the family records."
    ))
  }

  maximum + log(sum(exp(log_state - maximum)))
}

.normalize_log_state <- function(log_state, family_id, marker_id) {
  exp(log_state - .log_sum_exp(log_state, family_id, marker_id))
}

.validate_ref_sib_weights <- function(weight) {
  checkmate::assert_numeric(weight, any.missing = FALSE, lower = 0)
  if (any(!is.finite(weight)) || (length(weight) > 0L && all(weight == 0))) {
    cli::cli_abort("Reference-sibling weights must be finite, non-negative, and contain at least one positive value.")
  }
  invisible(weight)
}

.prepare_background <- function(genotype, test_ids, population_af = NULL) {
  if (!is.null(population_af)) {
    return(list(
      population_af = .population_af(genotype, population_af),
      frequency_source = "user_supplied",
      sample_ids = character(0)
    ))
  }

  sample_ids <- setdiff(rownames(genotype), test_ids)
  if (length(sample_ids) == 0L) {
    cli::cli_abort(
      "`population_af` is required when no non-test reference records are available."
    )
  }
  list(
    population_af = .population_af(genotype[sample_ids, , drop = FALSE]),
    frequency_source = "reference_records_unvalidated",
    sample_ids = sample_ids
  )
}

.filter_family_scores <- function(out) {
  supported <- rowSums(out$informative_marker) > 0L
  if (!any(supported)) {
    cli::cli_abort("At least one family must have family-specific marker evidence.")
  }
  if (all(supported)) {
    return(out)
  }

  family_ids <- rownames(out$informative_marker)[supported]
  out$log_bf_matrix <- out$log_bf_matrix[, family_ids, drop = FALSE]
  out$predictive_loglik_matrix <- out$predictive_loglik_matrix[, family_ids, drop = FALSE]
  out$paternal_half_sib_loglik_matrix <- out$paternal_half_sib_loglik_matrix[
    , family_ids,
    drop = FALSE
  ]
  out$maternal_half_sib_loglik_matrix <- out$maternal_half_sib_loglik_matrix[
    , family_ids,
    drop = FALSE
  ]
  out$relation_gap_matrix <- out$relation_gap_matrix[, family_ids, drop = FALSE]
  out$effective_marker_count <- out$effective_marker_count[, family_ids, drop = FALSE]
  out$relationship_effective_marker_count <- out$relationship_effective_marker_count[
    , family_ids,
    drop = FALSE
  ]
  out$informative_marker <- out$informative_marker[family_ids, , drop = FALSE]
  out$relationship_informative_marker <- out$relationship_informative_marker[
    family_ids, ,
    drop = FALSE
  ]
  if (!is.null(out$conflict_probability)) {
    out$conflict_probability <- out$conflict_probability[
      family_ids, ,
      drop = FALSE
    ]
  }
  out$mode_table <- out$mode_table[
    match(family_ids, out$mode_table$family_id), ,
    drop = FALSE
  ]
  out$parent_support <- out$parent_support[family_ids]
  out$ref_sib_support <- out$ref_sib_support[family_ids]
  out$record_log_bf <- out$record_log_bf[family_ids]
  if (!is.null(out$joint_model)) {
    out$joint_model$predictive_obs <- out$joint_model$predictive_obs[
      family_ids, , ,
      drop = FALSE
    ]
    out$joint_model$paternal_half_sib_obs <- out$joint_model$paternal_half_sib_obs[
      family_ids, , ,
      drop = FALSE
    ]
    out$joint_model$maternal_half_sib_obs <- out$joint_model$maternal_half_sib_obs[
      family_ids, , ,
      drop = FALSE
    ]
    out$joint_model$informative <- out$joint_model$informative[
      family_ids, ,
      drop = FALSE
    ]
    out$joint_model$relationship_informative <- out$joint_model$relationship_informative[
      family_ids, ,
      drop = FALSE
    ]
    out$joint_model$family_log_state <- out$joint_model$family_log_state[
      family_ids, , ,
      ,
      drop = FALSE
    ]
    out$joint_model$record_log_bf <- out$joint_model$record_log_bf[family_ids]
  }
  alternative <- .relationship_alternative(
    full_sib_loglik = out$predictive_loglik_matrix,
    paternal_half_sib_loglik = out$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = out$maternal_half_sib_loglik_matrix,
    unknown_loglik = out$background_loglik
  )
  out$relation_gap_matrix <- alternative$relation_gap
  out$relationship_alternative_loglik <- alternative$alternative_loglik
  out$top_alternative_relationship <- alternative$relationship
  out$top_alternative_family <- alternative$family_id
  out
}

.predictive_reliability <- function(effective_marker_count, mode_table) {
  reliability <- matrix(
    NA_real_,
    nrow = nrow(effective_marker_count),
    ncol = ncol(effective_marker_count),
    dimnames = dimnames(effective_marker_count)
  )

  for (ff in seq_len(ncol(reliability))) {
    family_id <- colnames(reliability)[[ff]]
    mode_row <- mode_table[match(family_id, mode_table$family_id), ]
    effective <- effective_marker_count[, ff]
    strength <-
      0.08 * log1p(effective) +
      0.25 * log1p(mode_row$n_ref_sibs) +
      0.35 * mode_row$n_known_parents
    reliability[, ff] <- ifelse(effective > 0, 1 - exp(-strength), 0)
  }

  reliability
}

.result_mode_label <- function(mode) {
  switch(mode,
    trio_ref_sib = "trio+ref_sib",
    duo_ref_sib = "duo+ref_sib",
    ref_sib_only = "ref_sib-only",
    trio_no_ref_sib = "parent-only",
    duo_no_ref_sib = "parent-only",
    unsupported = "unsupported",
    mode
  )
}

.empty_topk <- function() {
  data.frame(
    rank = integer(0),
    family_id = character(0),
    score = numeric(0),
    log_bf = numeric(0),
    conditional_log_bf = numeric(0),
    record_log_bf = numeric(0),
    family_log_prior_odds = numeric(0),
    conflict = numeric(0),
    effective_marker_count = integer(0),
    effective_block_count = integer(0),
    reference_family_status = character(0),
    candidate_family_set = character(0),
    joint_family_status = character(0),
    joint_support_n = integer(0),
    joint_activated = logical(0),
    best_mode = character(0),
    stringsAsFactors = FALSE
  )
}

.empty_assignment_row <- function(individual_id) {
  data.frame(
    individual_id = individual_id,
    assigned_family = "REJECT",
    status = "REJECT",
    reject_reason = "no_supported_evidence;",
    best_mode = NA_character_,
    top1_family = NA_character_,
    top1_score = NA_real_,
    top1_log_bf = NA_real_,
    top1_conditional_log_bf = NA_real_,
    top1_record_log_bf = NA_real_,
    top1_family_log_prior_odds = NA_real_,
    top1_posterior = NA_real_,
    unknown_posterior = NA_real_,
    top2_family = NA_character_,
    top2_score = NA_real_,
    top2_log_bf = NA_real_,
    top2_conditional_log_bf = NA_real_,
    top2_record_log_bf = NA_real_,
    score = NA_real_,
    evidence_score = NA_real_,
    reliability = NA_real_,
    confidence = NA_real_,
    family_gap_log_bf = NA_real_,
    known_vs_unknown_llr = NA_real_,
    unknown_margin = NA_real_,
    effective_marker_count = 0L,
    # `.decide_one` (R/assign.R:2513) always writes NA_integer_ for this
    # column, and the compiled path (`.decide_ranked`) is all NA as well;
    # this line originally wrote 0L, an existing drift, changed to NA for
    # consistency.
    effective_block_count = NA_integer_,
    # The next two columns are **the same two expressions** as
    # `parent_support` / `ref_sib_support` immediately below in `.decide_one`
    # (R/assign.R:2514-2515 versus :2516-2517) — mode$n_known_parents /
    # mode$n_ref_sibs. This line previously filled only the two support entries
    # and omitted the two count entries, so the column set was two columns
    # narrower than the scored rows — `do.call(rbind, ...)` therefore crashed
    # with "numbers of columns do not match" when some individuals had no
    # evidence.
    parent_evidence_count = 0L,
    ref_sib_evidence_count = 0L,
    parent_support = 0L,
    ref_sib_support = 0L,
    possible_parent_error = NA,
    possible_ref_sib_mislabel = NA,
    reference_family_status = NA_character_,
    candidate_family_set = NA_character_,
    family_identifiable = NA,
    joint_family_status = NA_character_,
    joint_support_n = NA_integer_,
    joint_activated = FALSE,
    stringsAsFactors = FALSE
  )
}

.pair_lookup <- function(marker_ids, population_af, error_rate) {
  relationships <- c("FS", "HS", "PO", "U", "DUP")
  probability <- array(0, c(length(marker_ids), 9L, 5L),
    dimnames = list(marker_ids, NULL, relationships)
  )
  offspring <- array(0, c(length(marker_ids), 9L, 3L))
  parent_prior <- matrix(0, length(marker_ids), 3L)
  transmission <- .transmission_array()
  for (marker in seq_along(marker_ids)) {
    prior <- .hwe_probs(population_af[marker])
    emission <- .genotype_emission(error_rate[marker])
    parent_prior[marker, ] <- prior
    child <- vapply(0:2, function(observed) {
      as.numeric(.offspring_obs_prob(transmission, emission, observed))
    }, numeric(9L))
    offspring[marker, , ] <- child
    fs <- crossprod(child, as.numeric(outer(prior, prior)) * child)
    hs <- po <- matrix(0, 3L, 3L)
    for (shared in seq_len(3L)) {
      conditional <- colSums(prior * child[shared + 3L * (0:2), , drop = FALSE])
      hs <- hs + prior[shared] * outer(conditional, conditional)
      po <- po + prior[shared] * 0.5 * (
        outer(emission[shared, ], conditional) + outer(conditional, emission[shared, ]))
    }
    background <- as.numeric(prior %*% emission)
    probability[marker, , "FS"] <- as.numeric(fs)
    probability[marker, , "HS"] <- as.numeric(hs)
    probability[marker, , "PO"] <- as.numeric(po)
    probability[marker, , "U"] <- as.numeric(outer(background, background))
    probability[marker, , "DUP"] <- as.numeric(crossprod(emission, prior * emission))
  }
  # `log_offspring` / `log_parent_prior` / `log_parent_pair_prior` are
  # per-call invariants of `.sibship_state()`. That function is called
  # once per family during reconstruction (the acceptance shape n=10000 has
  # 5000 families), and the split-candidate loop multiplies that again —
  # leaving these `log()` calls inside the function body recomputes the same 27
  # log values thousands of times. This matches the existing paired
  # `probability` / `log_probability` style.
  log_offspring <- log(offspring)
  list(
    probability = probability, log_probability = log(probability),
    relationship_ids = relationships, offspring = offspring,
    log_offspring = log_offspring,
    # Slice pre-storage: `.sibship_state()` materialises an n×9 matrix with
    # `x[, , observed]` on every call (and needs `matrix()` when the first
    # dimension is 1), while the slice's shape depends only on `lookup`. Go
    # through the same `.offspring_matrix()` to keep drop semantics
    # consistent.
    log_offspring_slice = lapply(
      seq_len(3L), function(observed) .offspring_matrix(log_offspring, observed)
    ),
    parent_prior = parent_prior, log_parent_prior = log(parent_prior),
    log_parent_pair_prior = log(
      parent_prior[, rep(1:3, 3), drop = FALSE] * parent_prior[, rep(1:3, each = 3), drop = FALSE]
    ),
    population_af = population_af, error_rate = error_rate
  )
}

# `x[, , observed]` drops to a bare vector when the first dimension is 1, but
# the caller wants an n × 9 matrix; when the first dimension is > 1 the slice
# is already a matrix, and `matrix()` just copies it for nothing (3.16% in the
# profile).
.offspring_matrix <- function(x, observed) {
  if (dim(x)[1L] > 1L) x[, , observed] else matrix(x[, , observed], 1L, 9L)
}

.pair_scores_r <- function(genotype, pairs, lookup) {
  first <- genotype[pairs[, 1L], , drop = FALSE]
  second <- genotype[pairs[, 2L], , drop = FALSE]
  valid <- !is.na(first) & !is.na(second)
  observed <- first + 1L + 3L * second
  observed[!valid] <- 1L
  marker <- rep(seq_len(ncol(genotype)), each = nrow(pairs))
  score <- matrix(0, nrow(pairs), length(lookup$relationship_ids),
    dimnames = list(NULL, lookup$relationship_ids)
  )
  for (relationship in seq_along(lookup$relationship_ids)) {
    table <- matrix(lookup$log_probability[, , relationship], nrow = ncol(genotype), ncol = 9L)
    contribution <- table[cbind(marker, as.vector(observed))]
    contribution[!as.vector(valid)] <- 0
    score[, relationship] <- rowSums(matrix(contribution, nrow(pairs)))
  }
  effective <- rowSums(valid)
  score[effective == 0L, ] <- NA_real_
  list(loglik = score, effective = effective)
}

.sibship_counts <- function(genotype) {
  vapply(0:2, function(value) colSums(genotype == value, na.rm = TRUE), numeric(ncol(genotype)))
}

.rows_logsum <- function(x) {
  maximum <- do.call(pmax, lapply(seq_len(ncol(x)), function(column) x[, column]))
  usable <- is.finite(maximum)
  # When every row is usable (the normal case in reconstruction: a -Inf row
  # maximum appears only when a whole column is missing), skip
  # `x[usable, , drop = FALSE] - maximum[usable]`: with an all-TRUE logical
  # subscript, R still copies the whole n×k table first, then copies
  # `maximum[usable]` as well.
  # Bitwise equivalence: `x[TRUE, ]` and `x` have the same content, and
  # `maximum[TRUE]` and `maximum` do too, so the subtraction, `rowSums`,
  # `log`, and the outer addition are all element-wise identical; the returned
  # `maximum + log(...)` is also bitwise identical to "`rep(-Inf, n)` then
  # assign the whole segment". Isolated measurement (n_marker=1129; the
  # differences below include this change and the omitted `rep(-Inf, n)`
  # together): n×9 173.370 -> 142.555 µs, n×3 82.720 -> 58.315 µs.
  if (all(usable)) return(maximum + log(rowSums(exp(x - maximum))))
  result <- rep(-Inf, nrow(x))
  result[usable] <- maximum[usable] + log(rowSums(exp(x[usable, , drop = FALSE] - maximum[usable])))
  result
}

# `posterior = FALSE` skips the two items needed only by the posterior
# (`exp(state - marginal)` and
# `posterior[!is.finite(marginal), ] <- NA_real_`). Split candidates and
# sibship decisions read only `loglik` / `conditional`, and those are the
# hottest call paths; only `.reconstruction_predictive()` actually reads
# `posterior` (the default TRUE keeps the original contract).
.sibship_state <- function(counts, lookup, posterior = TRUE) {
  n_marker <- nrow(counts)
  log_offspring_slice <- lookup$log_offspring_slice
  # The first round no longer starts from `matrix(0, n_marker, 9L)`: `0 + term`
  # is bitwise identical to `term` (under IEEE 754, 0 + x == x, including when
  # x is -Inf / NaN; the only exception is x = -0 giving +0, and `identical()`
  # does not distinguish ±0, while downstream consumption goes only through
  # `logsumexp` and `exp`), so this saves one n×9 allocation and one n×9
  # addition. `counts[, observed]` keeps its original drop behaviour (taking a
  # column of a single-row matrix still drops to a scalar, so the broadcast
  # semantics of `term[cond, ] <- 0` are unchanged).
  count <- counts[, 1L]
  child <- log_offspring_slice[[1L]] * count
  child[count == 0, ] <- 0
  for (observed in 2:3) {
    count <- counts[, observed]
    term <- log_offspring_slice[[observed]] * count
    term[count == 0, ] <- 0
    child <- child + term
  }
  log_parent_prior <- lookup$log_parent_prior
  state <- child + lookup$log_parent_pair_prior
  marginal <- .rows_logsum(state)
  # An explicit loop replaces `vapply()`: the return value is still an
  # n_marker × 3 matrix (`vapply()`'s `numeric(n_marker)` template collects by
  # column), saving three anonymous-function calls; the four log sums are
  # bitwise unchanged, so downstream
  # `log_parent_prior + first$conditional + ...` is unaffected.
  conditional <- matrix(0, n_marker, 3L)
  for (shared in seq_len(3L)) {
    conditional[, shared] <- .rows_logsum(
      child[, shared + 3L * (0:2), drop = FALSE] + log_parent_prior
    )
  }
  if (!posterior) {
    return(list(loglik = marginal, conditional = conditional))
  }
  result <- exp(state - marginal)
  result[!is.finite(marginal), ] <- NA_real_
  list(loglik = marginal, conditional = conditional, posterior = result)
}

.sibship_split_gap <- function(first_counts, second_counts, lookup, full_loglik) {
  first <- .sibship_state(first_counts, lookup, posterior = FALSE)
  second <- .sibship_state(second_counts, lookup, posterior = FALSE)
  independent <- sum(first$loglik + second$loglik)
  shared <- sum(.rows_logsum(
    lookup$log_parent_prior + first$conditional + second$conditional
  ))
  full_loglik - max(independent, shared)
}

# D2 first batch: cluster-level merge test (MergeGap, formal design §6.5) for
# two full-sib candidate clusters A/B against the truth baseline. It reuses only
# the existing 9-state per-locus counts and `lookup`'s frequency/error prior,
# introducing no empirical score. The three competing explanations sit on the
# same log marginal likelihood scale and can be subtracted directly:
#
#   loglik_same_pair      LL_same_pair(A∪B): both clusters are full sibs of one
#                         latent parent pair
#   loglik_distinct_pairs LL_distinct_pairs(A,B): the clusters each have their
#                         own independent latent parent pair
#   loglik_shared_parent  LL_shared_parent(A,B): both clusters are full sibs
#                         sharing one untyped parent. Without sex or parent-role
#                         evidence, paternal and maternal are not distinguished;
#                         the 9-state prior is symmetric in the two parents, so
#                         sharing the father and sharing the mother give the
#                         same value.
#
#   merge_gap = LL_same_pair - max(LL_distinct_pairs, LL_shared_parent)
#
# `merge_gap` is the **sum** of per-locus log-likelihood differences, and its
# magnitude grows with the number of informative markers: two raw gaps computed
# under different informative_markers are not directly comparable, and this
# helper applies no normalisation. Whether to merge needs a decision line and
# an effective-marker rule (including a minimum informative_markers) frozen in
# advance at the workflow layer; before that freeze this value is evidence for
# the ledger, not a decision.
#
# Effective-marker rule (an algebraic identity, not an approximation): when a
# locus has no observation for a cluster, that cluster's per-state observation
# term at the locus is all 1, the conditional term reduces to
# log(sum(p_prior)) = 0, and the three explanations are then strictly equal at
# that locus (all equal the other cluster's marginal alone) and cancel in the
# gap; at a locus where neither cluster has an observation all three are 0.
# Therefore:
#   effective_markers   markers with at least one observation in A∪B (these
#                       enter the absolute likelihood);
#   informative_markers markers with at least one observation in both clusters
#                       (these actually determine the gap).
# When `informative_markers == 0` the gap is not scorable, and `merge_gap` and
# `best_alternative` return NA — consistent with the NA semantics of
# `.pair_scores_r()`; the deciding party must check that count first and
# must not read the numeric 0 as "no support either way".
#
# If any of the three log likelihoods is non-finite (for example af/error make
# some observations probability-zero under every explanation, or -Inf - -Inf
# makes the gap NaN) it is likewise not scorable: the three components are
# returned as computed for diagnosis, and `merge_gap` and `best_alternative`
# are always NA — never a NaN paired with a label.
#
# `best_alternative` records the competing explanation that attains the
# denominator's maximum: "DISTINCT_PAIRS", "SHARED_PARENT", or "TIED" when
# tied. The tie test uses the same relative floating-point tolerance as
# `.relationship_alternative()`,
# `128 * .Machine$double.eps * max(1, abs(maximum))`: when the difference
# between shared and distinct falls within tolerance it reports "TIED" and does
# not lean arbitrarily toward either class; only beyond tolerance is the
# direction labelled. This helper makes no merge/reject decision; the decision
# line and search scope belong to the workflow layer.
#
# Input contract: `first_counts` / `second_counts` must be count matrices
# produced by `.sibship_counts()` — exactly 3 columns, identical
# dimensions, no NA/NaN/Inf, non-negative integer values, and row count equal
# to `lookup`'s marker count; anything else raises an error naming the input,
# with no unannounced reordering, selection, or repair.
.cluster_merge_gap <- function(first_counts, second_counts, lookup) {
  for (argument in c("first_counts", "second_counts")) {
    counts <- if (argument == "first_counts") first_counts else second_counts
    if (!is.matrix(counts) || ncol(counts) != 3L) {
      cli::cli_abort("`{argument}` must be a matrix with exactly 3 columns.")
    }
    if (any(!is.finite(counts))) {
      cli::cli_abort("`{argument}` must not contain NA, NaN or infinite values.")
    }
    if (any(counts < 0) || any(counts != floor(counts))) {
      cli::cli_abort("`{argument}` must contain non-negative integer counts.")
    }
  }
  if (!identical(dim(first_counts), dim(second_counts))) {
    cli::cli_abort("`first_counts` and `second_counts` must have identical dimensions.")
  }
  if (nrow(first_counts) != length(lookup$population_af)) {
    cli::cli_abort("`first_counts` and `second_counts` must have one row per marker in `lookup`.")
  }
  first <- .sibship_state(first_counts, lookup, posterior = FALSE)
  second <- .sibship_state(second_counts, lookup, posterior = FALSE)
  both <- .sibship_state(first_counts + second_counts, lookup, posterior = FALSE)
  loglik_same <- sum(both$loglik)
  loglik_distinct <- sum(first$loglik) + sum(second$loglik)
  loglik_shared <- sum(.rows_logsum(
    lookup$log_parent_prior + first$conditional + second$conditional
  ))
  observed_first <- rowSums(first_counts) > 0
  observed_second <- rowSums(second_counts) > 0
  informative <- sum(observed_first & observed_second)
  gap <- loglik_same - max(loglik_distinct, loglik_shared)
  alternative <- NA_character_
  scorable <- informative > 0L &&
    all(is.finite(c(loglik_same, loglik_distinct, loglik_shared, gap)))
  if (scorable) {
    maximum <- max(loglik_distinct, loglik_shared)
    tolerance <- 128 * .Machine$double.eps * max(1, abs(maximum))
    alternative <- if (loglik_shared > loglik_distinct + tolerance) {
      "SHARED_PARENT"
    } else if (loglik_distinct > loglik_shared + tolerance) {
      "DISTINCT_PAIRS"
    } else {
      "TIED"
    }
  } else {
    gap <- NA_real_
  }
  list(
    merge_gap = gap, best_alternative = alternative,
    loglik_same_pair = loglik_same, loglik_distinct_pairs = loglik_distinct,
    loglik_shared_parent = loglik_shared,
    effective_markers = sum(observed_first | observed_second),
    informative_markers = informative
  )
}

.parent_predictive_loglik <- function(genotype, probability) {
  n_family <- dim(probability)[1L]
  n_marker <- dim(probability)[2L]
  n_test <- nrow(genotype)
  result <- matrix(NA_real_, n_test, n_family)
  # Each individual's observed markers: all-missing individuals stay NA in
  # `result` and do not enter the block loop.
  observed_rows <- vector("list", n_test)
  for (i in seq_len(n_test)) {
    markers <- which(!is.na(genotype[i, ]))
    if (!length(markers)) next
    observed_rows[[i]] <- list(markers = markers, genotype = genotype[i, markers] + 1L)
  }
  scored <- which(!vapply(observed_rows, is.null, logical(1L)))
  # Backend availability is decided **outside** `if (length(scored))`, for the
  # same reason as in `.score_tests()`.
  score_backend <- .score_backend("parent_loglik_block_cpp")
  if (length(scored)) {
    # Same style as `.score_tests()`: log the whole block once, then
    # `dim<-` the three-dimensional table into `(block, 3 * markers)` in flat
    # order and locate slices with a matrix column subset. The third subscript
    # is a scalar genotype code, so each block extracts `block × observed
    # markers` elements (not × 3).
    #
    # Do not write
    # `rowSums(matrix(log_probability_all[index], size, length(markers)))`:
    # that path first lays out `index` (two `block × markers`-long rep
    # expansions plus one equally long addition), then does an equally long
    # fancy index, and finally materialises a matrix — three large allocations
    # on the `block × markers` scale, whereas a column subset needs only
    # `length(markers)` integer indices and copies by column.
    n_genotype <- dim(probability)[3L]
    family_block <- max(1L, min(n_family, as.integer(2^20 / max(1L, n_marker))))
    if (score_backend == "cpp") {
      observed_scored <- observed_rows[scored]
      markers_list <- lapply(observed_scored, `[[`, "markers")
      genotype_list <- lapply(observed_scored, `[[`, "genotype")
    }
    for (start in seq.int(1L, n_family, by = family_block)) {
      families <- seq.int(start, min(start + family_block - 1L, n_family))
      size <- length(families)
      log_probability_all <- log(probability[families, , , drop = FALSE])
      # The flat position of three-dimensional array element
      # (family, marker, genotype) is
      # `family + size * ((marker - 1) + n_marker * (genotype - 1))`;
      # `dim<-` does not reorder elements, so the column number is
      # `marker + n_marker * (genotype - 1)`.
      dim(log_probability_all) <- c(size, n_genotype * n_marker)
      if (score_backend == "cpp") {
        result[scored, families] <- .parent_loglik_block_cpp(
          log_probability_all, markers_list, genotype_list, n_marker
        )
        next
      }
      for (i in scored) {
        item <- observed_rows[[i]]
        cols <- item$markers + n_marker * (item$genotype - 1L)
        result[i, families] <- rowSums(log_probability_all[, cols, drop = FALSE])
      }
    }
  }
  result
}

# Offspring-only reconstruction likelihoods: HWE founders, Mendelian transmission,
# genotype-error/dropout emissions and count-weighted FS/HS restrictions.
# Preserve the inherited active finite-floor convention; zero times -Inf contributes zero.
.fs_transmission <- function() {
  .transmission_array()
}
.fs_emission <- function(e, delta) {
  out <- cbind((1 - delta) * .genotype_emission(e), delta)
  dimnames(out) <- NULL
  out
}
.fs_kernels <- function(p, n, e, delta, floor_bits, codes = NULL) {
  m <- length(p)
  tiny <- 2^(-floor_bits)
  h <- .hwe_probs_matrix(p)
  tm <- .fs_transmission()
  em <- .fs_emission(e, delta)
  te <- array(0, dim = c(4, 3, 3))
  for (a in 1:3) for (b in 1:3) te[, a, b] <- as.vector(crossprod(tm[a, b, ], em))
  gie <- array(0, dim = c(m, 4, 3))
  for (a in 1:3) gie[, , a] <- h %*% t(matrix(te[, a, ], nrow = 4, ncol = 3))
  p_all <- matrix(0, m, 4)
  for (a in 1:3) p_all <- p_all + h[, a] * gie[, , a]
  lh <- log2(pmax(h, tiny))
  l_te <- log2(pmax(te, tiny))
  l_gie <- log2(pmax(gie, tiny))
  lp <- log2(pmax(p_all, tiny))
  l_gie_t <- lapply(1:3, function(a) t(matrix(l_gie[, , a], nrow = m, ncol = 4)))
  list(
    m = m, p = p, n = n, codes = codes, e = e, delta = delta, floor_bits = floor_bits, tiny = tiny, h = h,
    Tm = tm, E = em, TE = te, giE = gie, P = p_all, lh = lh, lTE = l_te, lgiE = l_gie, lp = lp, lgiEt = l_gie_t,
      cell = NA_character_
  )
}
.fs_pair_matrices <- function(kern, idx = NULL) {
  codes <- if (is.null(idx)) kern$codes else kern$codes[idx, , drop = FALSE]
  n <- nrow(codes)
  m <- kern$m
  ll_fs <- matrix(0, n, n)
  ll_hs <- matrix(0, n, n)
  ll_u <- numeric(n)
  hits <- c(FS = 0L, HS = 0L)
  sw <- sqrt(kern$h)
  w9 <- array(0, dim = c(m, 3, 3))
  for (a in 1:3) for (b in 1:3) w9[, a, b] <- sw[, a] * sw[, b]
  te_flat <- matrix(kern$TE, nrow = 4, ncol = 9)
  tiny <- kern$tiny
  # Accumulate in row blocks so each temporary is block x n, not n x n. The
  # final llFS/llHS matrices are still full size because subset indexing needs
  # them, but the per-marker allocation churn is reduced.
  block_size <- min(n, 256L)
  row_blocks <- split(seq_len(n), ceiling(seq_len(n) / block_size))
  for (k in seq_len(m)) {
    ck <- codes[, k]
    wv <- as.vector(w9[k, , ])
    v <- te_flat[ck, , drop = FALSE] * rep(wv, each = n)
    gie_m <- kern$giE[k, , ]
    vh <- gie_m[ck, , drop = FALSE] * rep(sw[k, ], each = n)
    for (idx in row_blocks) {
      mk <- tcrossprod(v[idx, , drop = FALSE], v)
      hits[["FS"]] <- hits[["FS"]] + sum(mk <= 0)
      ll_fs[idx, ] <- ll_fs[idx, ] + log2(pmax(mk, tiny))
      mh <- tcrossprod(vh[idx, , drop = FALSE], vh)
      hits[["HS"]] <- hits[["HS"]] + sum(mh <= 0)
      ll_hs[idx, ] <- ll_hs[idx, ] + log2(pmax(mh, tiny))
    }
    ll_u <- ll_u + kern$lp[k, ck]
  }
  list(llU = ll_u, llFS = ll_fs, llHS = ll_hs, floor_hits = hits)
}
.fs_counts <- function(codes, idx) {
  sub <- codes[idx, , drop = FALSE]
  m <- ncol(codes)
  out <- matrix(0, 4, m)
  for (c in 1:4) out[c, ] <- colSums(sub == c)
  out
}
.fs_count_log_sum <- function(cnt, log_probability) {
  if (is.null(dim(log_probability)) && all(is.finite(log_probability))) {
    return(as.vector(crossprod(cnt, log_probability)))
  }
  terms <- cnt * log_probability
  zero_impossible <- cnt == 0 & is.infinite(log_probability) & log_probability < 0
  terms[zero_impossible] <- 0
  colSums(terms)
}
.fs_ll_hs <- function(kern, cnt) {
  m <- kern$m
  la <- matrix(0, m, 3)
  for (a in 1:3) la[, a] <- kern$lh[, a] + .fs_count_log_sum(cnt, kern$lgiEt[[a]])
  sum(.fs_logsumexp2(la))
}
.fs_ll_fs <- function(kern, cnt) {
  m <- kern$m
  la <- matrix(0, m, 9)
  for (a in 1:3) {
    for (b in 1:3) {
      la[, (a - 1L) * 3L + b] <- kern$lh[, a] + kern$lh[, b] + .fs_count_log_sum(
        cnt,
        kern$lTE[, a, b]
      )
    }
  }
  sum(.fs_logsumexp2(la))
}
.fs_log_a_family <- function(kern, cntf) {
  m <- kern$m
  out <- matrix(0, m, 3)
  for (a in 1:3) {
    la <- matrix(0, m, 3)
    for (b in 1:3) la[, b] <- kern$lh[, b] + .fs_count_log_sum(cntf, kern$lTE[, a, b])
    out[, a] <- .fs_logsumexp2(la)
  }
  out
}
.fs_ll_nested <- function(kern, log_a_list) {
  m <- kern$m
  acc <- matrix(0, m, 3)
  for (A in log_a_list) acc <- acc + A
  la <- matrix(0, m, 3)
  for (a in 1:3) la[, a] <- kern$lh[, a] + acc[, a]
  sum(.fs_logsumexp2(la))
}
.fs_single_ll <- function(kern) {
  m <- kern$m
  v <- numeric(kern$n)
  for (i in seq_len(kern$n)) v[i] <- sum(kern$lp[cbind(seq_len(m), kern$codes[i, ])])
  v
}
