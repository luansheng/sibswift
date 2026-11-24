# Static-block cache for the reference-sibling ref_check (design 10.5.8.2).
#
# One environment is created per `sibswift_check_references()` call and spans both
# passes of the reference-sibling ref_check. It holds the two blocks that do not
# depend on a round's responsibility vector: the per-family base block and the
# global reference-sibling table.
# Each block has its own key, and one key failing does not invalidate the other.
# Key values are serialized at admission, so a caller that later modifies an
# object in place cannot change the archived value. Nothing here is written to
# disk and nothing is shared between calls.
#
# A build of either block fills a local, unshared container and writes it to
# the cache once, after the fill loop (see `.build_family_models()`).
# Writing `cache$<container>[cell] <- value` inside the loop would copy the
# whole container on every write: the base block alone is 78 x 10,209 x 3 x 3
# doubles at G04 scale, and a per-cell fill makes a cold build quadratic in the
# markers. The prepare functions below therefore only return a plan; they never
# allocate or write. The commit drops the keys that vouch for the old content
# before it replaces any container, and writes the new keys only after every
# content write has succeeded. An error or interrupt inside the commit then
# leaves no valid key: the next use rebuilds, and no old key can be matched
# against new content.

.static_cache_new <- function() {
  cache <- new.env(parent = emptyenv())
  cache$base_global_key <- NULL
  cache$family_keys <- NULL
  cache$base_log_state <- NULL
  cache$base_log_background <- NULL
  cache$base_has_evidence <- NULL
  cache$ref_sib_key <- NULL
  cache$ref_sib_log_probability <- NULL
  cache
}

# The archived key. `NULL` means the value could not be serialized; every
# comparison against it then fails, so the block is recomputed.
.static_key <- function(value) {
  tryCatch(
    serialize(value, NULL, version = 3),
    error = function(e) NULL
  )
}

.static_key_matches <- function(stored, current) {
  if (is.null(stored) || is.null(current)) {
    return(FALSE)
  }
  isTRUE(tryCatch(identical(stored, current), error = function(e) FALSE))
}

.static_base_global_value <- function(genotype, family_ids,
                                           population_af, error_rate) {
  list(
    marker_names = colnames(genotype),
    n_marker = ncol(genotype),
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate
  )
}

# The base block reads only these two fields of a parent record (through
# `.parent_observation()`); identity and ref_check-state fields are not part of
# the key. `NULL[["sire_geno"]]` is `NULL`, so an empty record keys the same way
# as a record whose genotypes are both absent.
.static_family_value <- function(family_id, parent) {
  list(
    family_id = family_id,
    sire_geno = parent[["sire_geno"]],
    dam_geno = parent[["dam_geno"]]
  )
}

.static_ref_sib_value <- function(genotype, population_af, error_rate,
                                      ref_sib_contamination) {
  list(
    marker_names = colnames(genotype),
    n_marker = ncol(genotype),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
}

.static_base_shape_ok <- function(cache, n_family, n_marker,
                                       family_ids, marker_ids) {
  state <- cache$base_log_state
  background <- cache$base_log_background
  evidence <- cache$base_has_evidence
  if (!is.array(state) ||
      !identical(dim(state), c(n_family, n_marker, 3L, 3L))) {
    return(FALSE)
  }
  expected_state_names <- list(
    family_ids,
    marker_ids,
    sire_genotype = c("0", "1", "2"),
    dam_genotype = c("0", "1", "2")
  )
  if (!identical(dimnames(state), expected_state_names)) {
    return(FALSE)
  }
  expected_names <- list(family_ids, marker_ids)
  if (!is.matrix(background) ||
      !identical(dim(background), c(n_family, n_marker)) ||
      !identical(dimnames(background), expected_names)) {
    return(FALSE)
  }
  if (!is.matrix(evidence) ||
      !identical(dim(evidence), c(n_family, n_marker)) ||
      !identical(dimnames(evidence), expected_names)) {
    return(FALSE)
  }
  TRUE
}

.static_ref_sib_shape_ok <- function(cache, n_marker) {
  table <- cache$ref_sib_log_probability
  is.double(table) && is.array(table) &&
    identical(dim(table), c(n_marker, 3L, 3L, 3L))
}

# Validate the base key and the cached block's shape, then decide, family by
# family, whether its base can be read. Returns a plan and writes nothing:
# `reuse` says whether the cached containers may be bound, `reuse_family` says
# which requested families may be read, `family_keys` archives this build's key
# for every family on the axis, and `global_key` is this build's global key.
# The caller commits the plan after its fill loop.
#
# `family_axis` and `family_index` let a subset build read the same container.
# The container is laid out along the full family axis, so the global key and
# the shape check always use that axis; `family_ids` then names the families
# this build asks for and `family_index` gives their positions in the
# container. Both default to the requested families themselves, which is the
# expression every caller outside the reference check path runs.
.static_base_prepare <- function(cache, genotype, parent_entries,
                                      family_ids, population_af, error_rate,
                                      family_axis = family_ids,
                                      family_index = seq_along(family_ids)) {
  n_axis <- length(family_axis)
  n_marker <- ncol(genotype)
  marker_ids <- colnames(genotype)
  key <- .static_key(
    .static_base_global_value(
      genotype, family_axis, population_af, error_rate
    )
  )
  reuse <- .static_key_matches(cache$base_global_key, key) &&
    .static_base_shape_ok(
      cache, n_axis, n_marker, family_axis, marker_ids
    )
  # The first build of a block archives every family's key; later builds
  # compare and refresh only the families they recompute. A subset build
  # carries the full axis, so the archive has one slot per axis family; slots
  # outside this build are copied from the cache unchanged. `[<-` with a
  # one-element list keeps a `NULL` archive in place; `[[<-` with `NULL` would
  # delete the slot and shift every later family.
  reuse_family <- logical(length(family_ids))
  family_keys <- if (reuse && is.list(cache$family_keys) &&
                     length(cache$family_keys) == n_axis) {
    cache$family_keys
  } else {
    vector("list", n_axis)
  }
  for (position in seq_along(family_ids)) {
    family_id <- family_ids[[position]]
    slot <- family_index[[position]]
    current <- .static_key(
      .static_family_value(family_id, parent_entries[[family_id]])
    )
    reuse_family[[position]] <- reuse &&
      .static_key_matches(cache$family_keys[[slot]], current)
    family_keys[slot] <- list(current)
  }
  list(
    reuse = reuse,
    reuse_family = reuse_family,
    family_keys = family_keys,
    global_key = key
  )
}

# Read one family's base for one marker. The top-level shape was checked when
# the key was accepted; this is the per-slice check demanded before use. The
# stored block carries dimnames so the shape can be checked, while the original
# base matrix has none; they are removed here so the arithmetic sees exactly the
# object the uncached path builds.
.static_base_slice <- function(cache, family, marker) {
  log_state <- cache$base_log_state[family, marker, , ]
  log_background <- cache$base_log_background[[family, marker]]
  has_evidence <- cache$base_has_evidence[[family, marker]]
  dimnames(log_state) <- NULL
  malformed <- !identical(dim(log_state), c(3L, 3L)) ||
    anyNA(log_state) ||
    length(log_background) != 1L || is.na(log_background) ||
    length(has_evidence) != 1L || is.na(has_evidence)
  if (malformed) {
    cli::cli_abort(c(
      "The cached base block is malformed where it is read.",
      "x" = "Family position {family}, marker position {marker}.",
      "i" = "The ref_check aborts rather than use a base block that is only partly usable."
    ))
  }
  list(
    log_state = log_state,
    log_background = log_background,
    has_evidence = has_evidence
  )
}

# Validate the reference-sibling table key and shape. Returns a plan and writes
# nothing: `reuse` says whether the cached table may be read, `key` is this
# build's key. There is no partial reference-sibling table; `FALSE` rebuilds
# the whole table.
.static_ref_sib_prepare <- function(cache, genotype, population_af,
                                        error_rate, ref_sib_contamination) {
  n_marker <- ncol(genotype)
  key <- .static_key(
    .static_ref_sib_value(
      genotype, population_af, error_rate, ref_sib_contamination
    )
  )
  list(
    reuse = .static_key_matches(cache$ref_sib_key, key) &&
      .static_ref_sib_shape_ok(cache, n_marker),
    key = key
  )
}

# One marker's block of the reference-sibling table: observed genotype x sire x dam.
# The caller writes it into a local container; this function never touches the
# cache. Arithmetic and its order are the ones the uncached path has always
# used.
.static_ref_sib_fill <- function(transmission, emission, background_obs,
                                     ref_sib_contamination) {
  block <- array(NA_real_, dim = c(3L, 3L, 3L))
  for (observed in 0:2) {
    family_probability <- .offspring_obs_prob(
      transmission, emission, observed
    )
    robust_probability <-
      (1 - ref_sib_contamination) * family_probability +
      ref_sib_contamination * background_obs[[observed + 1L]]
    block[observed + 1L, , ] <- log(robust_probability)
  }
  block
}

# Write a build's content to the cache and its keys, with the old keys removed
# before any container is replaced and the new keys written only after every
# content write has succeeded. An error or interrupt anywhere inside the commit
# then leaves no valid key: the next use rebuilds, and no old key can be matched
# against new content. The containers are only bound here, not modified, so
# passing them to this function costs no copy.
#
# `base_complete` is `FALSE` when a cold build covered only a subset of the
# family axis: the local containers then hold `NA` outside that subset and must
# not be committed. A build on a full axis, and any partial rebuild that binds
# the cached containers, is complete.
.static_commit <- function(static_cache, base_plan, ref_sib_plan,
                                base_state, base_background, base_evidence,
                                ref_sib_table_local, base_reuse, base_changed,
                                base_complete = TRUE) {
  if (base_complete && (!base_reuse || base_changed)) {
    old_global_key <- static_cache$base_global_key
    static_cache$family_keys <- NULL
    static_cache$base_global_key <- NULL
    static_cache$base_log_state <- base_state
    static_cache$base_log_background <- base_background
    static_cache$base_has_evidence <- base_evidence
    static_cache$family_keys <- base_plan$family_keys
    static_cache$base_global_key <- if (base_reuse) {
      old_global_key
    } else {
      base_plan$global_key
    }
  }
  if (!ref_sib_plan$reuse) {
    static_cache$ref_sib_key <- NULL
    static_cache$ref_sib_log_probability <- ref_sib_table_local
    static_cache$ref_sib_key <- ref_sib_plan$key
  }
  invisible(NULL)
}

.static_ref_sib_slice <- function(cache, marker) {
  slice <- cache$ref_sib_log_probability[marker, , , ]
  if (!identical(dim(slice), c(3L, 3L, 3L)) || anyNA(slice)) {
    cli::cli_abort(c(
      "The cached reference-sibling table is malformed where it is read.",
      "x" = "Marker position {marker}.",
      "i" = "The ref_check aborts rather than use a reference-sibling table that is only partly usable."
    ))
  }
  slice
}
