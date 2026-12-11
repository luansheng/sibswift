# ============================================================================
# reference_loo.R — Conditional reference-sibling leave-one-out scoring
# ============================================================================
#
# Owns one ref_check round's leave-one-out score construction, LOO cache
# building, per-record classification and decision fields. The round loop,
# responsibility updates, state lifetime, freeze orchestration and the public
# entry remain in reference_check.R.

# The reference-sibling-axis split of the reference-sibling ref_check (design 10.5.2b, implementation
# order step two). Everything family-shaped -- the weighted reference-sibling table, the
# family models and the leave-one-out cache -- is assembled here, in the master,
# once for the round; a task then holds one reference sibling and reads that context as
# given. Every task of a round must see the same complete responsibility vector,
# the same family models and the same cache, and it does: they are built before
# the dispatch and nothing writes to them afterwards. The responsibility update,
# the global `max_change`, the stall count, the damping and the stopping rule
# stay in `.run_ref_sib_check()`, and they run only after this round's
# pieces have been merged back (design 10.5.2b, 10.5.2c).
#
# Design 10.5.8.3 adds a second decision before any of that: when `state` holds
# the previous build of the same ref_check call and every frozen input still
# matches, only the affected families' rows are rebuilt. The decision is made
# here, in the master, before any dispatch; the state never enters a worker.
.ref_sib_loo_scores <- function(genotype, parent_entries, ref_sibs,
                                    family_ids, responsibility, population_af,
                                    error_rate, ref_sib_contamination,
                                    n_cores = 1L, static_cache = NULL,
                                    state = NULL) {
  n_family <- length(family_ids)
  weighted_ref_sibs <- ref_sibs
  weighted_ref_sibs$weight <- ref_sibs$weight * responsibility[ref_sibs$individual_id]
  weighted_ref_sibs$weight[
    !is.finite(weighted_ref_sibs$weight) |
      weighted_ref_sibs$weight <= .Machine$double.eps
  ] <- 0
  attr(weighted_ref_sibs, "geno") <- attr(ref_sibs, "geno")

  domain <- .check_domain_value(
    genotype = genotype,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
  plan <- .check_partial_plan(
    previous = if (is.null(state)) NULL else state$previous,
    domain = domain,
    weighted_ref_sibs = weighted_ref_sibs,
    parent_entries = parent_entries,
    family_ids = family_ids,
    marker_ids = colnames(genotype)
  )

  # Full path: no usable previous state, a frozen input moved, or every family
  # affected. This is the expression the function has always run.
  if (is.null(plan) || length(plan$affected) == n_family) {
    built <- .ref_sib_loo_full(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache
    )
    .check_state_store(
      state = state,
      domain = domain,
      weighted_ref_sibs = weighted_ref_sibs,
      parent_entries = parent_entries,
      family_ids = family_ids,
      model = built$model,
      cache = built$cache,
      scores = built$scores,
      mode = "full",
      affected = if (is.null(plan)) character(0) else plan$affected
    )
    return(built$scores)
  }

  previous <- state$previous

  # Reuse path (design 10.5.8.3): no family moved, so every score column stays.
  # The two per-reference-sibling counts are still recomputed -- `peer_count` reads the
  # current responsibility vector directly.
  if (length(plan$affected) == 0L) {
    scores <- list(
      log_bf_matrix = previous$log_bf_matrix,
      effective_marker_count = previous$effective_marker_count,
      peer_count = .check_peer_count(ref_sibs, responsibility),
      parent_count = .check_parent_count(
        ref_sibs, previous$cache, family_ids
      )
    )
    .check_state_store(
      state = state,
      domain = domain,
      weighted_ref_sibs = weighted_ref_sibs,
      parent_entries = parent_entries,
      family_ids = family_ids,
      model = previous$model,
      cache = previous$cache,
      scores = scores,
      mode = "none",
      affected = plan$affected
    )
    return(scores)
  }

  # Partial path: rebuild the affected families; keep every other family's
  # model rows, cache rows and score columns bitwise as they were.
  affected <- plan$affected
  index <- match(affected, family_ids)
  sub_model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = weighted_ref_sibs,
    family_ids = affected,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = TRUE,
    static_cache = static_cache,
    static_family_axis = family_ids,
    static_family_index = index
  )
  model <- .check_splice_model(
    previous_model = previous$model,
    sub_model = sub_model,
    affected = affected,
    family_ids = family_ids
  )
  if (is.null(model)) {
    # The subset build did not have the shape the splice verifies. Rebuild in
    # full rather than read a shape that could not be checked.
    built <- .ref_sib_loo_full(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache
    )
    .check_state_store(
      state = state,
      domain = domain,
      weighted_ref_sibs = weighted_ref_sibs,
      parent_entries = parent_entries,
      family_ids = family_ids,
      model = built$model,
      cache = built$cache,
      scores = built$scores,
      mode = "full",
      affected = affected
    )
    return(built$scores)
  }
  cache <- .check_splice_cache(
    previous_cache = previous$cache,
    evidence = plan$evidence,
    affected = affected,
    family_ids = family_ids
  )
  scores <- .ref_sib_loo_partial(
    genotype = genotype,
    previous = previous,
    sub_model = sub_model,
    affected = affected,
    index = index,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    responsibility = responsibility,
    weighted_ref_sibs = weighted_ref_sibs,
    cache = cache
  )
  .check_state_store(
    state = state,
    domain = domain,
    weighted_ref_sibs = weighted_ref_sibs,
    parent_entries = parent_entries,
    family_ids = family_ids,
    model = model,
    cache = cache,
    scores = scores,
    mode = "partial",
    affected = affected
  )
  scores
}

# The full build, unchanged from the expression the function has always run.
# It returns the score matrices together with the family model and the
# leave-one-out cache, because the partial path keeps both for the next build.
.ref_sib_loo_full <- function(genotype, parent_entries, ref_sibs,
                                  family_ids, responsibility, weighted_ref_sibs,
                                  population_af, error_rate,
                                  ref_sib_contamination, n_cores,
                                  static_cache) {
  model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = weighted_ref_sibs,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = TRUE,
    static_cache = static_cache
  )
  cache <- .ref_sib_loo_cache(
    parent_entries = parent_entries,
    ref_sibs = weighted_ref_sibs,
    family_ids = family_ids,
    background_obs = model$background_obs,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    # The build just validated this table's key and shape; the leave-one-out
    # cache reads the same object instead of computing a second copy.
    ref_sib_log_probability = if (is.null(static_cache)) {
      NULL
    } else {
      static_cache$ref_sib_log_probability
    }
  )
  list(
    scores = .ref_sib_loo_score_model(
      genotype = genotype,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs,
      model = model,
      cache = cache,
      n_cores = n_cores
    ),
    model = model,
    cache = cache
  )
}

# Score one round's reference siblings against a model whose family axis is the round's
# complete `family_ids`. The parallel split and the serial expression are the
# ones this function has always had (design 10.5.2b); only the two callers
# around it moved.
.ref_sib_loo_score_model <- function(genotype, ref_sibs, family_ids,
                                         responsibility, weighted_ref_sibs,
                                         model, cache, n_cores) {
  n_ref_sib <- nrow(ref_sibs)
  # A family no reference can speak for at all: every cell of its column is
  # undecidable, whichever reference sibling asks. Decided once per round, in the master,
  # and read-only from here on.
  unsupported <- cache$parent_count == 0L & cache$positive_ref_sib_count == 0L
  ref_sib_geno <- attr(ref_sibs, "geno")

  if (n_cores > 1L && n_ref_sib > 1L) {
    pieces <- .parallel_map(
      seq_len(n_ref_sib),
      .ref_sib_loo_dispatch(
        genotype = genotype,
        ref_sibs = ref_sibs,
        family_ids = family_ids,
        responsibility = responsibility,
        weighted_ref_sibs = weighted_ref_sibs,
        unsupported = unsupported,
        model = model,
        cache = cache,
        ref_sib_geno = ref_sib_geno
      ),
      n_cores
    )
    return(.merge_ref_sib_loo(pieces, ref_sibs, family_ids))
  }

  # One lane, or one reference sibling: the expression this function has always run.
  scored <- .score_tests(
    test_genotype = genotype[ref_sibs$individual_id, , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative
  )
  log_bf <- scored$log_bf
  effective <- scored$effective
  peer_count <- integer(n_ref_sib)
  parent_count <- integer(n_ref_sib)
  log_bf[, unsupported] <- NA_real_
  effective[, unsupported] <- 0L

  for (ii in seq_len(n_ref_sib)) {
    cell <- .ref_sib_loo_cell(
      ii = ii, ref_sibs = ref_sibs, family_ids = family_ids,
      responsibility = responsibility, weighted_ref_sibs = weighted_ref_sibs,
      model = model, cache = cache, ref_sib_geno = ref_sib_geno
    )
    log_bf[ii, cell$family_index] <- cell$log_bf
    effective[ii, cell$family_index] <- cell$effective
    peer_count[[ii]] <- cell$peer_count
    parent_count[[ii]] <- cell$parent_count
  }

  list(
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = peer_count,
    parent_count = parent_count
  )
}

# Score only the affected families' columns (design 10.5.8.3, retention table).
# The score kernel is the same one-row-per-reference-sibling call over the subset model;
# every other column is copied from the previous build bitwise. Own-family
# leave-one-out cells are rewritten only for reference siblings whose recorded family is
# in `affected`. The unsupported mask is applied after scoring, so a family
# returning from unsupported to supported is scored afresh, never unmasked.
.ref_sib_loo_partial <- function(genotype, previous, sub_model,
                                     affected, index, ref_sibs,
                                     family_ids, responsibility,
                                     weighted_ref_sibs, cache) {
  scored <- .score_tests(
    test_genotype = genotype[ref_sibs$individual_id, , drop = FALSE],
    predictive_obs = sub_model$predictive_obs,
    paternal_half_sib_obs = sub_model$paternal_half_sib_obs,
    maternal_half_sib_obs = sub_model$maternal_half_sib_obs,
    background_obs = sub_model$background_obs,
    informative = sub_model$informative,
    relationship_informative = sub_model$relationship_informative
  )
  log_bf <- previous$log_bf_matrix
  effective <- previous$effective_marker_count
  log_bf[, index] <- scored$log_bf
  effective[, index] <- scored$effective
  unsupported <- cache$parent_count == 0L & cache$positive_ref_sib_count == 0L
  masked <- index[unsupported[index]]
  if (length(masked) > 0L) {
    log_bf[, masked] <- NA_real_
    effective[, masked] <- 0L
  }

  sub_cache <- .check_sub_cache(cache, index)
  ref_sib_geno <- attr(ref_sibs, "geno")
  for (ii in which(ref_sibs$family_id %in% affected)) {
    cell <- .ref_sib_loo_cell(
      ii = ii, ref_sibs = ref_sibs, family_ids = affected,
      responsibility = responsibility, weighted_ref_sibs = weighted_ref_sibs,
      model = sub_model, cache = sub_cache, ref_sib_geno = ref_sib_geno
    )
    log_bf[ii, index[[cell$family_index]]] <- cell$log_bf
    effective[ii, index[[cell$family_index]]] <- cell$effective
  }

  list(
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = .check_peer_count(ref_sibs, responsibility),
    parent_count = .check_parent_count(ref_sibs, cache, family_ids)
  )
}

# The closure handed to the dispatch (design 10.5.8.2, 10.5.8.6). Its
# environment holds only this round's model, leave-one-out cache and dispatch
# parameters -- the objects a task reads. The static block cache lives in the
# master's `.ref_sib_loo_scores()` frame and is deliberately absent: a PSOCK
# worker would otherwise serialize and receive the whole base block on every
# dispatch. The environment's parent is the package namespace, so the closure
# still resolves the scoring functions there.
.ref_sib_loo_dispatch <- function(genotype, ref_sibs, family_ids,
                                      responsibility, weighted_ref_sibs,
                                      unsupported, model, cache, ref_sib_geno) {
  context <- new.env(parent = environment(.ref_sib_loo_piece))
  context$genotype <- genotype
  context$ref_sibs <- ref_sibs
  context$family_ids <- family_ids
  context$responsibility <- responsibility
  context$weighted_ref_sibs <- weighted_ref_sibs
  context$unsupported <- unsupported
  context$model <- model
  context$cache <- cache
  context$ref_sib_geno <- ref_sib_geno
  fun <- function(ii) {
    .ref_sib_loo_piece(
      ii = ii, genotype = genotype, ref_sibs = ref_sibs,
      family_ids = family_ids, responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs, unsupported = unsupported,
      model = model, cache = cache, ref_sib_geno = ref_sib_geno
    )
  }
  environment(fun) <- context
  fun
}

# One reference sibling's task in the parallel path: its own row of the score matrix, plus
# the shared per-reference-sibling bookkeeping below. The row comes from the same
# `.score_tests()` the serial path calls once on all reference siblings -- the same
# function on one row instead of all rows -- so any discrepancy can only come
# from the dispatch itself, which is what the regression tests pin down. The
# call is left without a lane count on purpose: this code already runs inside a
# worker, and a second dispatch from here is refused (design 10.5.5, item 6).
.ref_sib_loo_piece <- function(ii, genotype, ref_sibs, family_ids,
                                   responsibility, weighted_ref_sibs, unsupported,
                                   model, cache, ref_sib_geno) {
  scored <- .score_tests(
    test_genotype = genotype[ref_sibs$individual_id[ii], , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative
  )
  row_log_bf <- scored$log_bf[1L, ]
  row_effective <- scored$effective[1L, ]
  row_log_bf[unsupported] <- NA_real_
  row_effective[unsupported] <- 0L
  cell <- .ref_sib_loo_cell(ii, ref_sibs, family_ids, responsibility,
                                weighted_ref_sibs, model, cache, ref_sib_geno)
  row_log_bf[[cell$family_index]] <- cell$log_bf
  row_effective[[cell$family_index]] <- cell$effective
  list(
    individual_id = ref_sibs$individual_id[[ii]],
    log_bf = row_log_bf,
    effective = row_effective,
    peer_count = cell$peer_count,
    parent_count = cell$parent_count
  )
}

# The per-reference-sibling bookkeeping both paths share: the two counts that travel beside
# the score row, and the leave-one-out cell of the reference sibling's own recorded family.
# `peer_count` counts the other reference siblings of the same family whose responsibility
# still stands at 0.5 or above, read off this round's complete vector exactly as
# the master built it before the dispatch.
.ref_sib_loo_cell <- function(ii, ref_sibs, family_ids, responsibility,
                                  weighted_ref_sibs, model, cache, ref_sib_geno) {
  family_id <- ref_sibs$family_id[[ii]]
  family_index <- match(family_id, family_ids)
  reduced_index <- seq_len(nrow(ref_sibs)) != ii
  peer_count <- sum(
    ref_sibs$family_id[reduced_index] == family_id &
      responsibility[ref_sibs$individual_id[reduced_index]] >= 0.5
  )
  parent_count <- cache$parent_count[[family_index]]
  ref_sib_is_positive <- weighted_ref_sibs$weight[[ii]] > .Machine$double.eps
  loo_ref_sib_count <- cache$positive_ref_sib_count[[family_index]] - ref_sib_is_positive
  if (parent_count == 0L && loo_ref_sib_count == 0L) {
    return(list(
      family_index = family_index,
      peer_count = peer_count,
      parent_count = parent_count,
      log_bf = NA_real_,
      effective = 0L
    ))
  }
  own_score <- .ref_sib_own_loo_score(
    observed = ref_sib_geno[ii, ],
    ref_sib_weight = weighted_ref_sibs$weight[[ii]],
    family_index = family_index,
    full_log_state = model$family_log_state,
    background_obs = model$background_obs,
    cache = cache
  )
  list(
    family_index = family_index,
    peer_count = peer_count,
    parent_count = parent_count,
    log_bf = own_score$log_bf,
    effective = own_score$effective
  )
}

# The per-round merge: pieces go back by position, and the reference-sibling and family
# axes are checked before anything is written (design 10.5.2c: merge first, then
# update responsibility, with the axes aligned). A piece that is missing, names
# another reference sibling, or carries a score row that is not this round's families in
# this round's order aborts the call -- a misplaced row would quietly score the
# wrong individual, which is exactly the kind of change this feature promises
# not to make.
.merge_ref_sib_loo <- function(pieces, ref_sibs, family_ids) {
  n_ref_sib <- nrow(ref_sibs)
  n_family <- length(family_ids)
  individual_ids <- ref_sibs$individual_id
  log_bf <- matrix(
    0, n_ref_sib, n_family,
    dimnames = list(individual_ids, family_ids)
  )
  effective <- matrix(
    0L, n_ref_sib, n_family,
    dimnames = list(individual_ids, family_ids)
  )
  peer_count <- integer(n_ref_sib)
  parent_count <- integer(n_ref_sib)
  for (ii in seq_len(n_ref_sib)) {
    piece <- pieces[[ii]]
    if (is.null(piece) ||
      !identical(piece$individual_id, individual_ids[[ii]])) {
      cli::cli_abort(c(
        "The reference-sibling-axis merge lost track at reference sibling {ii} of {n_ref_sib}.",
        "x" = paste(
          "Pieces are merged by position; a missing or misplaced piece would",
          "score the wrong individual."
        ),
        "i" = "The call aborts rather than returning mislabelled scores."
      ))
    }
    if (!identical(names(piece$log_bf), family_ids) ||
      !identical(names(piece$effective), family_ids)) {
      cli::cli_abort(c(
        "The piece for reference sibling {.val {individual_ids[[ii]]}} does not carry this round's families.",
        "x" = paste(
          "Its score row must hold one value per family, in the round's family",
          "order."
        ),
        "i" = "The call aborts rather than returning mislabelled scores."
      ))
    }
    # Check the payload's type and shape item by item (design §10.5.5 item 2);
    # see the helper below.
    .check_ref_sib_piece(piece, individual_ids[[ii]])
    log_bf[ii, ] <- piece$log_bf
    effective[ii, ] <- piece$effective
    peer_count[[ii]] <- piece$peer_count
    parent_count[[ii]] <- piece$parent_count
  }
  list(
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = peer_count,
    parent_count = parent_count
  )
}

# Type and shape checks for one reference-sibling payload slice (design §10.5.5 item 2):
# when the column names line up but the types do not, assignment happens
# quietly — a double gets truncated to integer (`effective` is an integer
# matrix), or an entire row is replaced by something else — and no result would
# reveal that this slice differs from the others. The same applies to the two
# evidence counts: each must be a single non-NA integer scalar, and unknown
# values (NA) are stopped here too.
.check_ref_sib_piece <- function(piece, individual_id) {
  shape_ok <- is.double(piece$log_bf) && is.integer(piece$effective) &&
    is.integer(piece$peer_count) && length(piece$peer_count) == 1L &&
    is.integer(piece$parent_count) && length(piece$parent_count) == 1L
  if (!shape_ok) {
    cli::cli_abort(c(
      paste(
        "The piece for reference sibling {.val {individual_id}} does not carry this",
        "round's scores in the shape they are built in."
      ),
      "x" = paste(
        "A score row is a double vector per family, a marker count is an",
        "integer vector per family, and the two evidence counts are one",
        "non-NA integer each."
      ),
      "i" = "The call aborts rather than writing a row the scores would silently absorb."
    ))
  }
  if (is.na(piece$peer_count) || is.na(piece$parent_count)) {
    cli::cli_abort(c(
      "The piece for reference sibling {.val {individual_id}} carries an unknown evidence count.",
      "x" = "Both counts are read off this round's inputs and are always known.",
      "i" = "The call aborts rather than writing an unknown into this round's record."
    ))
  }
  invisible(NULL)
}

# Validate a table handed in from the build before the leave-one-out cache reads
# it. The build checks its own table, and this boundary checks it again so a
# caller cannot pass a partly usable table into the scoring path.
.check_ref_sib_table <- function(ref_sib_log_probability, n_marker) {
  if (!is.double(ref_sib_log_probability) ||
      !is.array(ref_sib_log_probability) ||
      !identical(dim(ref_sib_log_probability), c(n_marker, 3L, 3L, 3L)) ||
      anyNA(ref_sib_log_probability)) {
    cli::cli_abort(c(
      "The reference-sibling table handed to the leave-one-out cache is malformed.",
      "x" = "Expected {n_marker} x 3 x 3 x 3 doubles with no missing values.",
      "i" = "The ref_check aborts rather than use a table that is only partly usable."
    ))
  }
  invisible(NULL)
}

.ref_sib_loo_cache <- function(parent_entries, ref_sibs, family_ids,
                                   background_obs, error_rate,
                                   ref_sib_contamination,
                                   ref_sib_log_probability = NULL) {
  n_marker <- nrow(background_obs)
  transmission <- .transmission_array()
  emission <- array(NA_real_, dim = c(n_marker, 3L, 3L))
  if (is.null(ref_sib_log_probability)) {
    ref_sib_log_probability <- array(NA_real_, dim = c(n_marker, 3L, 3L, 3L))
    for (marker in seq_len(n_marker)) {
      marker_emission <- .genotype_emission(error_rate[[marker]])
      emission[marker, , ] <- marker_emission
      for (observed in 0:2) {
        family_probability <- .offspring_obs_prob(
          transmission,
          marker_emission,
          observed
        )
        robust_probability <-
          (1 - ref_sib_contamination) * family_probability +
          ref_sib_contamination * background_obs[marker, observed + 1L]
        ref_sib_log_probability[marker, observed + 1L, , ] <- log(robust_probability)
      }
    }
  } else {
    .check_ref_sib_table(ref_sib_log_probability, n_marker)
    for (marker in seq_len(n_marker)) {
      marker_emission <- .genotype_emission(error_rate[[marker]])
      emission[marker, , ] <- marker_emission
    }
  }

  # One implementation for the full and the partial paths (design 10.5.8.3):
  # the counts and evidence blocks are read off the same inputs here and in
  # `.ref_sib_loo_evidence()`.
  evidence <- .ref_sib_loo_evidence(
    parent_entries = parent_entries,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    marker_ids = rownames(background_obs)
  )

  list(
    transmission = transmission,
    emission = emission,
    ref_sib_log_probability = ref_sib_log_probability,
    parent_evidence = evidence$parent_evidence,
    ref_sib_evidence_count = evidence$ref_sib_evidence_count,
    parent_count = evidence$parent_count,
    positive_ref_sib_count = evidence$positive_ref_sib_count
  )
}

.ref_sib_own_loo_score <- function(observed, ref_sib_weight, family_index,
                                       full_log_state, background_obs, cache) {
  n_marker <- length(observed)
  log_state <- full_log_state[family_index, , , , drop = FALSE]
  dim(log_state) <- c(n_marker, 3L, 3L)
  observed_marker <- which(!is.na(observed))
  if (ref_sib_weight > .Machine$double.eps && length(observed_marker) > 0L) {
    for (sire in 0:2) {
      for (dam in 0:2) {
        target <- observed_marker + sire * n_marker + dam * 3 * n_marker
        source <- observed_marker + observed[observed_marker] * n_marker +
          sire * 3 * n_marker + dam * 9 * n_marker
        log_state[target] <- log_state[target] -
          ref_sib_weight * cache$ref_sib_log_probability[source]
      }
    }
  }

  removed_evidence <- integer(n_marker)
  if (ref_sib_weight > .Machine$double.eps) {
    removed_evidence[observed_marker] <- 1L
  }
  has_evidence <- cache$parent_evidence[family_index, ] |
    cache$ref_sib_evidence_count[family_index, ] - removed_evidence > 0L
  predictive <- matrix(NA_real_, n_marker, 3L)
  family_id <- dimnames(full_log_state)[[1L]][[family_index]]
  marker_ids <- rownames(background_obs)
  transmission <- lapply(seq_len(3L), function(genotype) {
    cache$transmission[, , genotype]
  })
  for (marker in seq_len(n_marker)) {
    state_probability <- .normalize_log_state(
      log_state[marker, , ],
      family_id = family_id,
      marker_id = marker_ids[[marker]]
    )
    child_probability <- c(
      sum(state_probability * transmission[[1L]]),
      sum(state_probability * transmission[[2L]]),
      sum(state_probability * transmission[[3L]])
    )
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

.classify_ref_sib_scores <- function(ref_sibs, log_bf_matrix,
                                         effective_marker_count, peer_count,
                                         parent_count, ref_sib_mislabel_prior,
                                         tau_ref_sib_bf, tau_ref_sib_gap_bf,
                                         min_ref_sib_posterior,
                                         min_effective_markers) {
  out <- data.frame(
    individual_id = ref_sibs$individual_id,
    recorded_family = ref_sibs$family_id,
    original_weight = ref_sibs$weight,
    status = NA_character_,
    recorded_family_log_bf = NA_real_,
    recorded_family_posterior = NA_real_,
    best_hypothesis = NA_character_,
    best_log_bf = NA_real_,
    best_posterior = NA_real_,
    best_alternative = NA_character_,
    best_alternative_type = NA_character_,
    best_alternative_log_bf = NA_real_,
    own_vs_alternative_gap_log_bf = NA_real_,
    unknown_posterior = NA_real_,
    suggested_family = NA_character_,
    effective_marker_count = integer(nrow(ref_sibs)),
    best_effective_marker_count = integer(nrow(ref_sibs)),
    peer_ref_sib_count = peer_count,
    known_parent_count = parent_count,
    responsibility = NA_real_,
    loo_converged = NA,
    stringsAsFactors = FALSE
  )
  family_ids <- colnames(log_bf_matrix)
  n_alternative <- length(family_ids)
  background_index <- n_alternative + 1L

  for (ii in seq_len(nrow(ref_sibs))) {
    recorded_family <- ref_sibs$family_id[[ii]]
    recorded_index <- match(recorded_family, family_ids)
    family_bf <- stats::setNames(
      as.numeric(log_bf_matrix[ii, , drop = TRUE]),
      family_ids
    )
    own_bf <- family_bf[[recorded_index]]
    own_effective <- effective_marker_count[ii, recorded_index]
    out$recorded_family_log_bf[[ii]] <- own_bf
    out$effective_marker_count[[ii]] <- own_effective

    log_prior <- rep(
      log(ref_sib_mislabel_prior / n_alternative),
      background_index
    )
    names(log_prior) <- c(family_ids, "UNKNOWN")
    log_prior[[recorded_index]] <- log1p(-ref_sib_mislabel_prior)
    hypothesis_bf <- c(family_bf, UNKNOWN = 0)
    hypothesis_bf[is.na(hypothesis_bf)] <- -Inf
    log_weight <- hypothesis_bf + log_prior
    posterior <- .normalize_log_weights(log_weight)
    order_index <- .rank_hypotheses(log_weight)
    best_index <- order_index[[1L]]
    best <- names(log_weight)[[best_index]]
    best_is_background <- best_index == background_index
    alternatives <- setdiff(seq_along(log_weight), recorded_index)
    alternative_index <- .rank_hypotheses(log_weight[alternatives])
    best_alternative_index <- alternatives[alternative_index[[1L]]]
    best_alternative <- names(log_weight)[[best_alternative_index]]

    out$recorded_family_posterior[[ii]] <- posterior[[recorded_index]]
    out$best_hypothesis[[ii]] <- best
    out$best_log_bf[[ii]] <- hypothesis_bf[[best_index]]
    out$best_posterior[[ii]] <- posterior[[best_index]]
    best_effective <- if (best_is_background) {
      own_effective
    } else {
      effective_marker_count[ii, best_index]
    }
    out$best_effective_marker_count[[ii]] <- best_effective
    out$best_alternative[[ii]] <- best_alternative
    out$best_alternative_type[[ii]] <- if (
      best_alternative_index == background_index
    ) {
      "background"
    } else {
      "family"
    }
    out$best_alternative_log_bf[[ii]] <- hypothesis_bf[[best_alternative_index]]
    out$own_vs_alternative_gap_log_bf[[ii]] <-
      log_weight[[recorded_index]] - log_weight[[best_alternative_index]]
    out$unknown_posterior[[ii]] <- posterior[[background_index]]

    own_supported <- is.finite(own_bf) && own_effective >= min_effective_markers
    own_decisive <- own_supported &&
      own_bf >= tau_ref_sib_bf &&
      out$own_vs_alternative_gap_log_bf[[ii]] >= tau_ref_sib_gap_bf &&
      posterior[[recorded_index]] >= min_ref_sib_posterior
    alternative_gap <- if (length(order_index) >= 2L) {
      log_weight[[order_index[[1L]]]] - log_weight[[order_index[[2L]]]]
    } else {
      Inf
    }
    alternative_decisive <- best_index != recorded_index &&
      posterior[[best_index]] >= min_ref_sib_posterior &&
      alternative_gap >= tau_ref_sib_gap_bf
    known_alternative_decisive <- alternative_decisive &&
      !best_is_background &&
      best_effective >= min_effective_markers &&
      hypothesis_bf[[best_index]] >= tau_ref_sib_bf

    decision <- .ref_sib_decision(
      own_supported = own_supported,
      own_decisive = own_decisive,
      known_alternative_decisive = known_alternative_decisive,
      unknown_decisive = alternative_decisive && best_is_background,
      best = best
    )
    out$status[[ii]] <- decision$status
    out$suggested_family[[ii]] <- decision$suggested_family
  }

  out
}

.ref_sib_decision <- function(own_supported, own_decisive,
                                  known_alternative_decisive,
                                  unknown_decisive, best) {
  if (own_decisive) {
    return(list(status = "CONFIRMED", suggested_family = NA_character_))
  }
  if (known_alternative_decisive) {
    return(list(status = "MISASSIGNED", suggested_family = best))
  }
  if (own_supported && unknown_decisive) {
    return(list(status = "OUTLIER", suggested_family = NA_character_))
  }
  status <- if (own_supported) "AMBIGUOUS" else "INSUFFICIENT_INFORMATION"
  list(status = status, suggested_family = NA_character_)
}
