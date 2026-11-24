# Partial rebuild for the reference-sibling ref_check (design 10.5.8.3, section C).
#
# One `.run_ref_sib_check()` call scores its reference siblings once per
# iteration and once more after the loop when the last update moved the
# responsibility vector.
# Between two builds the only inputs that can move are the responsibility
# vector (through the effective reference-sibling weights) and the parent
# genotypes, so a build can keep every family whose inputs did not move and
# rebuild only the rest.
#
# The state is a plain list held in an environment created inside one ref_check
# call. It never leaves that call and is never written to disk. A domain check
# freezes every other input; when any of them differs, the next build is a full
# rebuild and the state is replaced. Nothing here can widen what the scoring
# functions read: the family models and the leave-one-out cache are built by the
# same functions the full path calls.

# The frozen inputs of the domain (design 10.5.8.3, first paragraph). The
# reference-sibling roster, its order and genotype table enter whole so a
# reference sibling added, dropped, reordered or re-genotyped closes the partial
# path. Effective reference-sibling weights are deliberately absent: they are
# the change source the rules below track.
.check_domain_value <- function(genotype, ref_sibs, family_ids,
                                     population_af, error_rate,
                                     ref_sib_contamination) {
  list(
    ref_sib_id = ref_sibs$individual_id,
    ref_sib_family = ref_sibs$family_id,
    ref_sib_geno = attr(ref_sibs, "geno"),
    family_ids = family_ids,
    marker_names = colnames(genotype),
    n_marker = ncol(genotype),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
}

# One comparison rule for the whole module. `num.eq = FALSE` separates `0` from
# `-0`; `single.NA = FALSE` separates `NA` from `NaN` (design 10.5.8.7).
.check_bitwise <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

# The parent fields the family base block reads, one vector per family, in
# `family_ids` order. Identity fields are absent on purpose: the base block does
# not read them, and `parent_count` is recomputed every build.
.check_parent_signature <- function(parent_entries, family_ids) {
  list(
    sire_geno = lapply(family_ids, function(family_id) {
      parent_entries[[family_id]][["sire_geno"]]
    }),
    dam_geno = lapply(family_ids, function(family_id) {
      parent_entries[[family_id]][["dam_geno"]]
    })
  )
}

# Every count and evidence block the leave-one-out cache derives from the
# current inputs. The full path and the partial path call this one function, so
# the two cannot drift apart. `.ref_sib_loo_cache()` delegates here.
.ref_sib_loo_evidence <- function(parent_entries, ref_sibs, family_ids,
                                      marker_ids) {
  n_family <- length(family_ids)
  n_marker <- length(marker_ids)
  parent_evidence <- matrix(FALSE, n_family, n_marker)
  parent_count <- integer(n_family)
  for (family in seq_along(family_ids)) {
    parent <- parent_entries[[family_ids[[family]]]]
    parent_count[[family]] <- .known_parent_count(parent)
    if (is.null(parent)) {
      next
    }
    sire <- parent$sire_geno
    dam <- parent$dam_geno
    sire_evidence <- if (is.null(sire)) rep(FALSE, n_marker) else !is.na(sire)
    dam_evidence <- if (is.null(dam)) rep(FALSE, n_marker) else !is.na(dam)
    parent_evidence[family, ] <- sire_evidence | dam_evidence
  }

  ref_sib_geno <- attr(ref_sibs, "geno")
  ref_sib_evidence_count <- matrix(0L, n_family, n_marker)
  positive_ref_sib_count <- integer(n_family)
  for (ref_sib in seq_len(nrow(ref_sibs))) {
    if (ref_sibs$weight[[ref_sib]] <= .Machine$double.eps) {
      next
    }
    family <- match(ref_sibs$family_id[[ref_sib]], family_ids)
    positive_ref_sib_count[[family]] <- positive_ref_sib_count[[family]] + 1L
    ref_sib_evidence_count[family, ] <-
      ref_sib_evidence_count[family, ] + as.integer(!is.na(ref_sib_geno[ref_sib, ]))
  }
  dimnames(parent_evidence) <- list(family_ids, marker_ids)
  dimnames(ref_sib_evidence_count) <- dimnames(parent_evidence)

  list(
    parent_evidence = parent_evidence,
    ref_sib_evidence_count = ref_sib_evidence_count,
    parent_count = parent_count,
    positive_ref_sib_count = positive_ref_sib_count
  )
}

# Each shape check below returns a single logical. They are kept separate so
# every one stays small enough to read at a glance; `.check_state_ok()`
# joins them with `&&`, which stops at the first `FALSE` before any field is
# read from an object of the wrong type.
#
# A retained field is reusable only when its dimensions, its axis labels and
# its storage type all match the frozen inputs. Checking dimensions alone lets
# a reversed family axis or a widened integer through, and the `none` path
# would then return it without another look (review of PR #70, P1).
.check_state_array_ok <- function(value, shape, axes, type) {
  typeof(value) == type &&
    identical(dim(value), shape) &&
    identical(dimnames(value), axes)
}

.check_state_vector_ok <- function(value, size, type, labels = NULL) {
  is.null(dim(value)) &&
    typeof(value) == type &&
    length(value) == size &&
    identical(names(value), labels)
}

# A parent axis holds one entry per family: `NULL` when no genotype was
# supplied, otherwise an unnamed atomic genotype vector with one value per
# marker.
.check_parent_axis_ok <- function(axis, n_family, n_marker) {
  is.list(axis) &&
    length(axis) == n_family &&
    all(vapply(axis, function(entry) {
      is.null(entry) ||
        (is.numeric(entry) && is.null(dim(entry)) && length(entry) == n_marker)
    }, logical(1)))
}

.check_state_parents_ok <- function(parents, n_family, n_marker) {
  is.list(parents) &&
    identical(names(parents), c("sire_geno", "dam_geno")) &&
    .check_parent_axis_ok(parents$sire_geno, n_family, n_marker) &&
    .check_parent_axis_ok(parents$dam_geno, n_family, n_marker)
}

.check_state_scores_ok <- function(log_bf_matrix, effective_marker_count,
                                        ref_sib_ids, family_ids) {
  shape <- c(length(ref_sib_ids), length(family_ids))
  axes <- list(ref_sib_ids, family_ids)
  .check_state_array_ok(log_bf_matrix, shape, axes, "double") &&
    .check_state_array_ok(
      effective_marker_count, shape, axes, "integer"
    )
}

.check_model_observed_ok <- function(model, n_family, n_marker,
                                                axes) {
  shape <- c(n_family, n_marker, 3L)
  .check_state_array_ok(
    model$predictive_obs, shape, axes, "double"
  ) &&
    .check_state_array_ok(
      model$paternal_half_sib_obs, shape, axes, "double"
    ) &&
    .check_state_array_ok(
      model$maternal_half_sib_obs, shape, axes, "double"
    )
}

.check_model_state_ok <- function(model, n_family, n_marker, axes) {
  .check_state_array_ok(
    model$family_log_state, c(n_family, n_marker, 3L, 3L), axes, "double"
  )
}

.check_model_family_ok <- function(model, n_family, n_marker,
                                              axes) {
  shape <- c(n_family, n_marker)
  .check_state_array_ok(
    model$informative, shape, axes, "logical"
  ) &&
    .check_state_array_ok(
      model$relationship_informative, shape, axes, "logical"
    )
}

.check_model_bg_ok <- function(model, n_marker, axes) {
  .check_state_array_ok(
    model$background_obs, c(n_marker, 3L), axes, "double"
  )
}

.check_model_record_ok <- function(model, n_family, family_ids) {
  .check_state_vector_ok(
    model$record_log_bf, n_family, "double", family_ids
  )
}

.check_state_model_ok <- function(model, family_ids, marker_ids) {
  n_family <- length(family_ids)
  n_marker <- length(marker_ids)
  observed_axes <- list(family_ids, marker_ids, c("0", "1", "2"))
  family_axes <- list(family_ids, marker_ids)
  state_axes <- list(
    family_ids, marker_ids,
    sire_genotype = c("0", "1", "2"),
    dam_genotype = c("0", "1", "2")
  )
  is.list(model) &&
    .check_model_observed_ok(
      model, n_family, n_marker, observed_axes
    ) &&
    .check_model_state_ok(
      model, n_family, n_marker, state_axes
    ) &&
    .check_model_family_ok(
      model, n_family, n_marker, family_axes
    ) &&
    .check_model_bg_ok(
      model, n_marker, list(marker_ids, c("0", "1", "2"))
    ) &&
    .check_model_record_ok(model, n_family, family_ids)
}

.check_cache_static_ok <- function(cache, n_marker) {
  .check_state_array_ok(
    cache$transmission, c(3L, 3L, 3L), NULL, "double"
  ) &&
    .check_state_array_ok(
      cache$emission, c(n_marker, 3L, 3L), NULL, "double"
    ) &&
    .check_state_array_ok(
      cache$ref_sib_log_probability, c(n_marker, 3L, 3L, 3L), NULL, "double"
    )
}

.check_cache_family_ok <- function(cache, n_family, n_marker,
                                              axes) {
  shape <- c(n_family, n_marker)
  .check_state_array_ok(
    cache$parent_evidence, shape, axes, "logical"
  ) &&
    .check_state_array_ok(
      cache$ref_sib_evidence_count, shape, axes, "integer"
    )
}

.check_cache_count_ok <- function(cache, n_family) {
  .check_state_vector_ok(
    cache$parent_count, n_family, "integer"
  ) &&
    .check_state_vector_ok(
      cache$positive_ref_sib_count, n_family, "integer"
    )
}

.check_state_cache_ok <- function(cache, family_ids, marker_ids) {
  n_family <- length(family_ids)
  n_marker <- length(marker_ids)
  is.list(cache) &&
    .check_cache_static_ok(cache, n_marker) &&
    .check_cache_family_ok(
      cache, n_family, n_marker, list(family_ids, marker_ids)
    ) &&
    .check_cache_count_ok(cache, n_family)
}

# Shape checks on the previous state. A malformed state closes the partial
# path, and the caller rebuilds in full rather than reading a shape it cannot
# verify (design 10.5.8.3, "fail closed").
.check_state_ok <- function(previous, ref_sib_ids, family_ids, marker_ids) {
  if (!is.list(previous)) {
    return(FALSE)
  }
  needed <- c(
    "domain", "weights", "parents", "model", "cache",
    "log_bf_matrix", "effective_marker_count"
  )
  if (!all(needed %in% names(previous))) {
    return(FALSE)
  }
  .check_state_vector_ok(
    previous$weights, length(ref_sib_ids), "double"
  ) &&
    .check_state_parents_ok(
      previous$parents, length(family_ids), length(marker_ids)
    ) &&
    .check_state_scores_ok(
      previous$log_bf_matrix, previous$effective_marker_count,
      ref_sib_ids, family_ids
    ) &&
    .check_state_model_ok(previous$model, family_ids, marker_ids) &&
    .check_state_cache_ok(previous$cache, family_ids, marker_ids)
}

# Build the state kept between two builds of one ref_check call.
.check_state_new <- function(domain, weights, parents, model, cache,
                                  log_bf_matrix, effective_marker_count) {
  list(
    domain = domain,
    weights = weights,
    parents = parents,
    model = model,
    cache = cache,
    log_bf_matrix = log_bf_matrix,
    effective_marker_count = effective_marker_count
  )
}

.check_state_store <- function(state, domain, weighted_ref_sibs,
                                    parent_entries, family_ids, model, cache,
                                    scores, mode, affected) {
  if (is.null(state)) {
    return(invisible(NULL))
  }
  state$previous <- .check_state_new(
    domain = domain,
    weights = weighted_ref_sibs$weight,
    parents = .check_parent_signature(parent_entries, family_ids),
    model = model,
    cache = cache,
    log_bf_matrix = scores$log_bf_matrix,
    effective_marker_count = scores$effective_marker_count
  )
  state$last_mode <- mode
  state$last_affected <- affected
  invisible(NULL)
}

# The three affected-family rules of design 10.5.8.3. Rule one maps every
# reference sibling whose effective weight moved to its recorded family; rule
# two reads the two parent genotype fields through the same ruler as the base
# key; rule three is the safety net: a family whose recomputed counts, evidence
# or support status differ from the previous build is rebuilt even when the
# first two rules see nothing.
.check_affected_families <- function(previous, weighted_ref_sibs, parents,
                                          evidence, family_ids) {
  current_weights <- weighted_ref_sibs$weight
  previous_weights <- previous$weights
  weight_moved <- if (length(previous_weights) != length(current_weights)) {
    rep(TRUE, length(current_weights))
  } else {
    !vapply(seq_along(current_weights), function(index) {
      .check_bitwise(current_weights[[index]], previous_weights[[index]])
    }, logical(1))
  }
  affected <- unique(as.character(weighted_ref_sibs$family_id[weight_moved]))

  previous_parents <- previous$parents
  parent_moved <- vapply(seq_along(family_ids), function(position) {
    !.check_bitwise(
      parents$sire_geno[[position]], previous_parents$sire_geno[[position]]
    ) ||
      !.check_bitwise(
        parents$dam_geno[[position]], previous_parents$dam_geno[[position]]
      )
  }, logical(1))

  previous_cache <- previous$cache
  count_moved <- vapply(seq_along(family_ids), function(position) {
    !.check_bitwise(
      evidence$parent_count[[position]],
      previous_cache$parent_count[[position]]
    ) ||
      !.check_bitwise(
        evidence$positive_ref_sib_count[[position]],
        previous_cache$positive_ref_sib_count[[position]]
      ) ||
      !.check_bitwise(
        evidence$parent_evidence[position, ],
        previous_cache$parent_evidence[position, ]
      ) ||
      !.check_bitwise(
        evidence$ref_sib_evidence_count[position, ],
        previous_cache$ref_sib_evidence_count[position, ]
      )
  }, logical(1))

  union(affected, family_ids[parent_moved | count_moved])
}

# Decide between the full path, the reuse path and the partial path. `NULL`
# means the full path: no previous state, a state that fails its shape checks,
# or any frozen input that moved. The returned `evidence` is computed once here
# from the current inputs and travels into the cache splice.
.check_partial_plan <- function(previous, domain, weighted_ref_sibs,
                                     parent_entries, family_ids, marker_ids) {
  if (is.null(previous) ||
    !.check_state_ok(
      previous, weighted_ref_sibs$individual_id, family_ids, marker_ids
    ) ||
    !.check_bitwise(domain, previous$domain)) {
    return(NULL)
  }
  parents <- .check_parent_signature(parent_entries, family_ids)
  evidence <- .ref_sib_loo_evidence(
    parent_entries = parent_entries,
    ref_sibs = weighted_ref_sibs,
    family_ids = family_ids,
    marker_ids = marker_ids
  )
  list(
    affected = .check_affected_families(
      previous, weighted_ref_sibs, parents, evidence, family_ids
    ),
    parents = parents,
    evidence = evidence
  )
}

# Shape checks on the six family-shaped outputs of a subset build, split by
# output group. Anything unexpected returns `FALSE`, and the caller rebuilds in
# full; a shape that cannot be verified is never spliced.
.check_sub_observed_ok <- function(sub_model, affected, marker_ids) {
  shape <- c(length(affected), length(marker_ids), 3L)
  axes <- list(affected, marker_ids, c("0", "1", "2"))
  identical(dim(sub_model$predictive_obs), shape) &&
    identical(dimnames(sub_model$predictive_obs), axes) &&
    identical(dim(sub_model$paternal_half_sib_obs), shape) &&
    identical(dimnames(sub_model$paternal_half_sib_obs), axes) &&
    identical(dim(sub_model$maternal_half_sib_obs), shape) &&
    identical(dimnames(sub_model$maternal_half_sib_obs), axes)
}

.check_sub_state_ok <- function(sub_model, affected, marker_ids) {
  shape <- c(length(affected), length(marker_ids), 3L, 3L)
  axes <- list(
    affected, marker_ids,
    sire_genotype = c("0", "1", "2"),
    dam_genotype = c("0", "1", "2")
  )
  identical(dim(sub_model$family_log_state), shape) &&
    identical(dimnames(sub_model$family_log_state), axes)
}

.check_sub_family_ok <- function(sub_model, affected, marker_ids) {
  shape <- c(length(affected), length(marker_ids))
  axes <- list(affected, marker_ids)
  identical(dim(sub_model$informative), shape) &&
    identical(dimnames(sub_model$informative), axes) &&
    identical(dim(sub_model$relationship_informative), shape) &&
    identical(dimnames(sub_model$relationship_informative), axes)
}

.check_sub_model_ok <- function(sub_model, affected, marker_ids) {
  .check_sub_observed_ok(sub_model, affected, marker_ids) &&
    .check_sub_state_ok(sub_model, affected, marker_ids) &&
    .check_sub_family_ok(sub_model, affected, marker_ids) &&
    identical(dim(sub_model$background_obs), c(length(marker_ids), 3L)) &&
    is.character(names(sub_model$record_log_bf)) &&
    identical(names(sub_model$record_log_bf), affected)
}

# Splice the subset build into the previous full model. The six family-shaped
# outputs move by family position; `record_log_bf` moves by name. `background_obs`
# is a marker x 3 table and cannot be cut by family, so it must match the
# previous table bitwise; a mismatch returns `NULL` and the caller rebuilds.
.check_splice_model <- function(previous_model, sub_model, affected,
                                     family_ids) {
  marker_ids <- dimnames(previous_model$predictive_obs)[[2L]]
  if (!.check_sub_model_ok(sub_model, affected, marker_ids) ||
    !.check_bitwise(sub_model$background_obs, previous_model$background_obs) ||
    anyNA(match(affected, names(previous_model$record_log_bf)))) {
    return(NULL)
  }
  index <- match(affected, family_ids)
  model <- previous_model
  model$predictive_obs[index, , ] <- sub_model$predictive_obs
  model$paternal_half_sib_obs[index, , ] <- sub_model$paternal_half_sib_obs
  model$maternal_half_sib_obs[index, , ] <- sub_model$maternal_half_sib_obs
  model$informative[index, ] <- sub_model$informative
  model$relationship_informative[index, ] <- sub_model$relationship_informative
  model$family_log_state[index, , , ] <- sub_model$family_log_state
  model$record_log_bf[affected] <- sub_model$record_log_bf
  model
}

# Refresh the leave-one-out cache. The three static fields stay as they are
# (the domain check covers their inputs). `parent_evidence` is refreshed only
# for affected families; the four count and evidence fields are recomputed
# globally in `.ref_sib_loo_evidence()` and written whole.
.check_splice_cache <- function(previous_cache, evidence, affected,
                                     family_ids) {
  index <- match(affected, family_ids)
  cache <- previous_cache
  cache$parent_evidence[index, ] <-
    evidence$parent_evidence[index, , drop = FALSE]
  cache$ref_sib_evidence_count <- evidence$ref_sib_evidence_count
  cache$parent_count <- evidence$parent_count
  cache$positive_ref_sib_count <- evidence$positive_ref_sib_count
  cache
}

# The cache view that `.ref_sib_loo_cell()` reads for a subset build: rows
# follow `affected` order, which is also the family axis of the subset model.
.check_sub_cache <- function(cache, index) {
  list(
    transmission = cache$transmission,
    emission = cache$emission,
    ref_sib_log_probability = cache$ref_sib_log_probability,
    parent_evidence = cache$parent_evidence[index, , drop = FALSE],
    ref_sib_evidence_count =
      cache$ref_sib_evidence_count[index, , drop = FALSE],
    parent_count = cache$parent_count[index],
    positive_ref_sib_count = cache$positive_ref_sib_count[index]
  )
}

# `peer_count` reads the current responsibility vector directly, not the
# effective weights: a reference sibling whose original weight is zero stays at
# weight zero whatever its responsibility does, so a responsibility crossing 0.5
# moves the count without moving any affected-family weight. It is recomputed
# globally every build, exactly as the retention table requires.
.check_peer_count <- function(ref_sibs, responsibility) {
  n_ref_sib <- nrow(ref_sibs)
  peer_count <- integer(n_ref_sib)
  for (ii in seq_len(n_ref_sib)) {
    reduced <- seq_len(n_ref_sib) != ii
    peer_count[[ii]] <- sum(
      ref_sibs$family_id[reduced] == ref_sibs$family_id[[ii]] &
        responsibility[ref_sibs$individual_id[reduced]] >= 0.5
    )
  }
  peer_count
}

.check_parent_count <- function(ref_sibs, cache, family_ids) {
  cache$parent_count[match(ref_sibs$family_id, family_ids)]
}
