# ============================================================================
# test-ref_check-static-cache.R -- section B of the reference check rebuild governance
# (design sibswift-X section 10.5.8.2): the two static blocks of the reference-sibling ref_check
# are built once per `check_reference_records()` call and read back while their
# keys hold. The matrix is rows 6-12 of section 10.5.8.7; row 19 (the PSOCK
# dispatch closure) is here too because the closure is built on this path.
#
# The blocks are the per-family base (prior grid, parent emission sweeps,
# `log_background`, `has_evidence`) and the global reference-sibling table. The base key
# guards the marker axis, `family_ids` order, `population_af` and `error_rate`;
# each family also has its own key over `family_id`, `sire_geno` and `dam_geno`;
# the reference-sibling table key guards the marker axis, `population_af`, `error_rate` and
# `ref_sib_contamination`. The two keys never invalidate each other.
#
# Every comparison of values here uses the design's comparator:
# `identical(x, y, num.eq = FALSE, single.NA = FALSE)`.
# ============================================================================

.static_fixture <- function(n_families = 6L, n_snps = 30L,
                            n_offspring_per_family = 3L,
                            n_ref_sibs_per_family = 2L,
                            parent_error_rate = 0, seed = 90909L) {
  simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = n_offspring_per_family,
    n_ref_sibs_per_family = n_ref_sibs_per_family,
    n_unknown = 0L,
    parent_error_rate = parent_error_rate,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  )
}

.static_components <- function(sim) {
  genotype <- sim$genotype
  parent_entries <- .complete_parent_entries(
    .normalize_parents(sim$parents, genotype),
    sort(unique(sim$parents$family_id))
  )
  ref_sibs <- .prepare_ref_sibs(sim$ref_sibs, genotype)
  list(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sibs,
    family_ids = sort(union(names(parent_entries), unique(ref_sibs$family_id))),
    population_af = .population_af(genotype),
    error_rate = rep(0.001, ncol(genotype)),
    ref_sib_contamination = 0.01
  )
}

.static_model <- function(comp, static_cache = NULL,
                          parent_entries = comp$parent_entries,
                          population_af = comp$population_af,
                          error_rate = comp$error_rate,
                          ref_sib_contamination = comp$ref_sib_contamination,
                          family_ids = comp$family_ids,
                          ref_sibs = comp$ref_sibs) {
  # These tests instrument the pure-R helpers and their cache counters. Native
  # cached builds are covered separately in the H3 model tests.
  withr::with_options(list(sibswift.h3_family_model = "r"), {
    .build_family_models(
      genotype = comp$genotype,
      parent_entries = parent_entries,
      ref_sib_table = ref_sibs,
      family_ids = family_ids,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      return_log_state = TRUE,
      static_cache = static_cache
    )
  })
}

.static_change_sire <- function(parent_entries, family_id) {
  changed <- parent_entries
  entry <- changed[[family_id]]
  sire <- entry$sire_geno
  entry$sire_geno <- ifelse(is.na(sire), 0L, (sire + 1L) %% 3L)
  storage.mode(entry$sire_geno) <- "integer"
  changed[[family_id]] <- entry
  changed
}

.static_counts <- function() {
  counts <- new.env(parent = emptyenv())
  counts$base <- 0L
  counts$ref_sib <- 0L
  counts$fill <- 0L
  counts
}

.static_reset_counts <- function(counts) {
  counts$base <- 0L
  counts$ref_sib <- 0L
  counts$fill <- 0L
}

# The design's comparator, kept explicit. `expect_identical()` in testthat 3e
# forwards extra arguments to `waldo::compare()`, which has no `num.eq`; the
# exact comparison therefore goes through `identical()` itself.
.expect_static_identical <- function(object, expected, info = NULL) {
  testthat::expect_true(
    identical(object, expected, num.eq = FALSE, single.NA = FALSE),
    info = info
  )
}

# Load the counters and forward to the real functions. The base helper is
# called once per invalid family per marker; the offspring probability is
# called three times per marker only when the reference-sibling table is rebuilt; the
# table fill itself runs once per marker on a rebuild.
.static_count_bindings <- function(counts) {
  original_base <- .family_marker_base
  original_prob <- .offspring_obs_prob
  original_fill <- .static_ref_sib_fill
  testthat::local_mocked_bindings(
    .family_marker_base = function(...) {
      counts$base <- counts$base + 1L
      original_base(...)
    },
    .offspring_obs_prob = function(...) {
      counts$ref_sib <- counts$ref_sib + 1L
      original_prob(...)
    },
    .static_ref_sib_fill = function(...) {
      counts$fill <- counts$fill + 1L
      original_fill(...)
    },
    .package = test_pkg_name(), # nolint: object_usage_linter. # helper fn
    # Register the teardown on the test frame, not on this helper's frame:
    # a teardown on the helper would fire as soon as the helper returns.
    .env = parent.frame()
  )
}

test_that("the second build with the same keys reads both blocks instead of rebuilding them", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)

  first <- .static_model(comp, cache)
  expect_identical(counts$base, length(comp$family_ids) * ncol(comp$genotype))
  expect_identical(counts$ref_sib, 3L * ncol(comp$genotype))

  .static_reset_counts(counts)
  second <- .static_model(comp, cache)
  expect_identical(counts$base, 0L)
  expect_identical(counts$ref_sib, 0L)
  .expect_static_identical(second, first)
})

test_that("a weight change leaves both keys alone and reuses both blocks", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)

  first_ref_sibs <- comp$ref_sibs
  first_ref_sibs$weight <- rep(1, nrow(first_ref_sibs))
  .static_model(comp, cache, ref_sibs = first_ref_sibs)

  # The weight is not in either key: only the dynamic accumulation may move.
  second_ref_sibs <- comp$ref_sibs
  second_ref_sibs$weight <- seq(0.2, 1, length.out = nrow(second_ref_sibs))
  .static_reset_counts(counts)
  cached <- .static_model(comp, cache, ref_sibs = second_ref_sibs)
  expect_identical(counts$base, 0L)
  expect_identical(counts$ref_sib, 0L)

  plain <- .static_model(comp, NULL, ref_sibs = second_ref_sibs)
  .expect_static_identical(cached, plain)
})

test_that("one changed family invalidates only that family's base block", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)

  .static_model(comp, cache)

  changed_id <- comp$family_ids[[3L]]
  changed <- .static_change_sire(comp$parent_entries, changed_id)
  .static_reset_counts(counts)
  cached <- .static_model(comp, cache, parent_entries = changed)
  expect_identical(counts$base, ncol(comp$genotype))
  expect_identical(counts$ref_sib, 0L)

  plain <- .static_model(comp, NULL, parent_entries = changed)
  .expect_static_identical(cached, plain)
})

test_that("a marker-axis change invalidates both blocks", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)
  .static_model(comp, cache)

  renamed <- comp$genotype
  colnames(renamed) <- paste0("RENAMED", seq_len(ncol(renamed)))
  renamed_comp <- comp
  renamed_comp$genotype <- renamed
  renamed_ref_sibs <- comp$ref_sibs
  colnames(attr(renamed_ref_sibs, "geno")) <- colnames(renamed)

  .static_reset_counts(counts)
  cached <- .static_model(renamed_comp, cache, ref_sibs = renamed_ref_sibs)
  expect_identical(counts$base, length(comp$family_ids) * ncol(renamed))
  expect_identical(counts$ref_sib, 3L * ncol(renamed))

  plain <- .static_model(renamed_comp, NULL, ref_sibs = renamed_ref_sibs)
  .expect_static_identical(cached, plain)
})

test_that("population_af and error_rate changes invalidate both blocks", {
  comp <- .static_components(.static_fixture())

  for (change in c("population_af", "error_rate")) {
    cache <- .static_cache_new()
    counts <- .static_counts()
    .static_count_bindings(counts)
    .static_model(comp, cache)

    changed <- comp
    if (identical(change, "population_af")) {
      changed$population_af <- comp$population_af
      changed$population_af[[1L]] <- 0.3
    } else {
      changed$error_rate <- comp$error_rate
      changed$error_rate[[1L]] <- 0.002
    }

    .static_reset_counts(counts)
    cached <- .static_model(changed, cache)
    expect_identical(counts$base, length(comp$family_ids) * ncol(comp$genotype))
    expect_identical(counts$ref_sib, 3L * ncol(comp$genotype))

    plain <- .static_model(changed, NULL)
    .expect_static_identical(cached, plain)
  }
})

test_that("ref_sib_contamination invalidates only the reference-sibling table", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)
  .static_model(comp, cache)

  changed <- comp
  changed$ref_sib_contamination <- 0.02
  .static_reset_counts(counts)
  cached <- .static_model(changed, cache)
  expect_identical(counts$base, 0L)
  expect_identical(counts$ref_sib, 3L * ncol(comp$genotype))

  plain <- .static_model(changed, NULL)
  .expect_static_identical(cached, plain)
})

test_that("a family_ids order change invalidates only the base blocks", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)
  .static_model(comp, cache)

  reversed <- rev(comp$family_ids)
  .static_reset_counts(counts)
  cached <- .static_model(comp, cache, family_ids = reversed)
  expect_identical(counts$base, length(reversed) * ncol(comp$genotype))
  expect_identical(counts$ref_sib, 0L)

  plain <- .static_model(comp, NULL, family_ids = reversed)
  .expect_static_identical(cached, plain)
})

test_that("a missing, mis-shaped or mis-named block is rebuilt, never partly read", {
  comp <- .static_components(.static_fixture())
  plain <- .static_model(comp)

  corruptions <- list(
    missing_base = function(cache) {
      cache$base_log_state <- NULL
    },
    wrong_base_dim = function(cache) {
      cache$base_log_state <- array(
        NA_real_,
        dim = c(1L, 1L, 3L, 3L)
      )
    },
    wrong_base_names = function(cache) {
      dimnames(cache$base_log_state)[[1L]] <- paste0("WRONG", seq_along(comp$family_ids))
    },
    missing_table = function(cache) {
      cache$ref_sib_log_probability <- NULL
    },
    wrong_table_dim = function(cache) {
      cache$ref_sib_log_probability <- array(
        NA_real_,
        dim = c(1L, 3L, 3L, 3L)
      )
    }
  )

  for (name in names(corruptions)) {
    cache <- .static_cache_new()
    .static_model(comp, cache)
    corruptions[[name]](cache)
    rebuilt <- .static_model(comp, cache)
    .expect_static_identical(rebuilt, plain, info = name)
  }
})

test_that("an unreadable family archive rebuilds that family only", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)
  .static_model(comp, cache)

  cache$family_keys[2L] <- list("not a serialized key")
  .static_reset_counts(counts)
  rebuilt <- .static_model(comp, cache)
  expect_identical(counts$base, ncol(comp$genotype))
  expect_identical(counts$ref_sib, 0L)

  plain <- .static_model(comp)
  .expect_static_identical(rebuilt, plain)
})

test_that("a malformed block at the point of use aborts instead of being partly read", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  .static_model(comp, cache)

  cache$base_log_state[1L, 1L, 1L, 1L] <- NA_real_
  expect_error(
    .static_base_slice(cache, 1L, 1L),
    "cached base block is malformed"
  )

  cache$ref_sib_log_probability[1L, 1L, 1L, 1L] <- NA_real_
  expect_error(
    .static_ref_sib_slice(cache, 1L),
    "cached reference-sibling table is malformed"
  )

  cache$base_log_state <- array(NA_real_, dim = c(2L, 3L, 3L, 3L))
  expect_error(
    .static_base_slice(cache, 1L, 1L),
    "cached base block is malformed"
  )
})

test_that("a cold build allocates each container once, not once per cell", {
  comp <- .static_components(
    .static_fixture(n_families = 10L, n_snps = 120L)
  )
  cache <- .static_cache_new()

  profile <- tempfile(fileext = ".out")
  utils::Rprofmem(profile, threshold = 16384)
  on.exit(utils::Rprofmem(NULL), add = TRUE)
  invisible(.static_model(comp, cache))
  utils::Rprofmem(NULL)
  lines <- readLines(profile, warn = FALSE)
  unlink(profile)
  sizes <- suppressWarnings(as.numeric(sub("^(\\d+).*$", "\\1", lines)))
  sizes <- sizes[is.finite(sizes)]

  # A fill that writes through `cache$<container>[cell] <- value` copies the
  # base container (10 x 120 x 3 x 3 doubles) for every one of the 1,200
  # cells: about 111 MB of allocations above the 16 KB threshold. A local
  # fill allocates each container once, so the whole build stays far below
  # one twentieth of that volume.
  n_cell <- length(comp$family_ids) * ncol(comp$genotype)
  state_bytes <- n_cell * 9L * 8L
  per_cell_volume <- n_cell * state_bytes
  expect_lt(sum(sizes), per_cell_volume / 20)
})

test_that("a build that fails midway leaves the cache unwritten", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  original <- .family_marker_base
  calls <- 0L
  testthat::local_mocked_bindings(
    .family_marker_base = function(...) {
      calls <<- calls + 1L
      if (calls == 40L) {
        stop("injected fill failure")
      }
      original(...)
    },
    .package = test_pkg_name()
  )

  expect_error(.static_model(comp, cache), "injected fill failure")
  expect_null(cache$base_log_state)
  expect_null(cache$base_log_background)
  expect_null(cache$base_has_evidence)
  expect_null(cache$family_keys)
  expect_null(cache$base_global_key)
  expect_null(cache$ref_sib_log_probability)
  expect_null(cache$ref_sib_key)
})

test_that("a failed partial rebuild leaves the previous block usable", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  first <- .static_model(comp, cache)
  snapshot <- list(
    base_log_state = cache$base_log_state,
    base_log_background = cache$base_log_background,
    base_has_evidence = cache$base_has_evidence,
    family_keys = cache$family_keys,
    base_global_key = cache$base_global_key,
    ref_sib_log_probability = cache$ref_sib_log_probability,
    ref_sib_key = cache$ref_sib_key
  )

  changed <- .static_change_sire(comp$parent_entries, comp$family_ids[[2L]])
  original <- .family_marker_base
  calls <- 0L
  testthat::local_mocked_bindings(
    .family_marker_base = function(...) {
      calls <<- calls + 1L
      if (calls == 5L) {
        stop("injected rebuild failure")
      }
      original(...)
    },
    .package = test_pkg_name()
  )
  expect_error(
    .static_model(comp, cache, parent_entries = changed),
    "injected rebuild failure"
  )

  for (field in names(snapshot)) {
    testthat::expect_true(
      identical(cache[[field]], snapshot[[field]],
                num.eq = FALSE, single.NA = FALSE),
      info = field
    )
  }

  # The untouched block still answers: a fresh call reuses it and matches the
  # build that filled it.
  .expect_static_identical(.static_model(comp, cache), first)
})

test_that("a cold build of a family subset commits no partial base block", {
  # Design 10.5.8.3: a partial ref_check build asks for a subset of the families
  # but reads the container laid out along the full family axis. A cold build
  # of a subset fills only that subset's slots, so the block is incomplete and
  # must not be committed under a valid key; the next use rebuilds. The reference-sibling
  # table does not depend on the family axis and is committed as usual.
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  subset <- comp$family_ids[seq_len(2L)]
  .build_family_models(
    genotype = comp$genotype,
    parent_entries = comp$parent_entries,
    ref_sib_table = comp$ref_sibs,
    family_ids = subset,
    population_af = comp$population_af,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination,
    return_log_state = TRUE,
    static_cache = cache,
    static_family_axis = comp$family_ids,
    static_family_index = match(subset, comp$family_ids)
  )
  expect_null(cache$base_global_key)
  expect_null(cache$base_log_state)
  expect_null(cache$base_log_background)
  expect_null(cache$base_has_evidence)
  expect_null(cache$family_keys)
  expect_false(is.null(cache$ref_sib_key))
  expect_false(is.null(cache$ref_sib_log_probability))
})

test_that("a base commit interrupted after its first content write leaves no key to match", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  first <- .static_model(comp, cache)
  changed <- .static_change_sire(comp$parent_entries, comp$family_ids[[2L]])
  new_truth <- .static_model(comp, NULL, parent_entries = changed)

  # The commit replaces `base_log_state` first. Make the next content write
  # fail: content is then half replaced. The keys that described the old
  # content must already be gone, otherwise a later call could match one of
  # them and read the replaced container.
  lockBinding("base_log_background", cache)
  on.exit(unlockBinding("base_log_background", cache), add = TRUE)
  expect_error(
    .static_model(comp, cache, parent_entries = changed),
    "locked binding"
  )
  unlockBinding("base_log_background", cache)
  expect_null(cache$family_keys)
  expect_null(cache$base_global_key)

  # Both the old and the changed inputs must rebuild to their own uncached
  # truth; neither may reuse the half-committed content.
  .expect_static_identical(.static_model(comp, cache), first)
  .expect_static_identical(
    .static_model(comp, cache, parent_entries = changed),
    new_truth
  )
})

test_that("a reference-sibling table commit interrupted before its key is restored leaves no usable table", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  first <- .static_model(comp, cache)

  changed <- comp
  changed$ref_sib_contamination <- 0.02
  new_truth <- .static_model(changed, NULL)

  # Simulate the interruption between the table write and the key write: the
  # invalidation write (NULL) is accepted, every attempt to install a real key
  # fails. On the old content-first ordering the table was already replaced
  # while the old key survived; on the new one the key is gone before the
  # table is touched.
  stored <- cache$ref_sib_key
  rm("ref_sib_key", envir = cache)
  makeActiveBinding("ref_sib_key", function(value) {
    if (missing(value)) {
      return(stored)
    }
    if (is.null(value)) {
      stored <<- NULL
      return(invisible(NULL))
    }
    stop("injected reference-sibling commit failure")
  }, cache)

  expect_error(
    .static_model(changed, cache),
    "injected reference-sibling commit failure"
  )
  expect_null(cache$ref_sib_key)

  # Restore a regular binding so later commits can proceed, seeded with what
  # the interrupted commit left behind (NULL under the new ordering).
  rm("ref_sib_key", envir = cache)
  cache$ref_sib_key <- stored

  # Neither input may read the replaced table without a key: both rebuild and
  # match their own uncached truth.
  .expect_static_identical(.static_model(comp, cache), first)
  .expect_static_identical(.static_model(changed, cache), new_truth)
})

test_that("a second ref_check pass with five changed parent records rebuilds five bases", {
  comp <- .static_components(.static_fixture(n_families = 6L))
  cache <- .static_cache_new()
  counts <- .static_counts()
  .static_count_bindings(counts)
  .static_model(comp, cache)

  changed <- comp$parent_entries
  for (family_id in comp$family_ids[1:5]) {
    changed <- .static_change_sire(changed, family_id)
  }
  .static_reset_counts(counts)
  cached <- .static_model(comp, cache, parent_entries = changed)
  expect_identical(counts$base, 5L * ncol(comp$genotype))
  expect_identical(counts$ref_sib, 0L)

  plain <- .static_model(comp, NULL, parent_entries = changed)
  .expect_static_identical(cached, plain)
})

test_that("the two ref_check passes share one cache and match the uncached ref_check", {
  sim <- .static_fixture(n_snps = 120L, parent_error_rate = 0.5, seed = 17L)
  counter <- new.env(parent = emptyenv())
  counter$passes <- 0L
  original <- .run_ref_sib_check
  testthat::local_mocked_bindings(
    .run_ref_sib_check = function(...) {
      counter$passes <- counter$passes + 1L
      original(...)
    }
  )

  on <- suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs,
    min_effective_markers = 10, max_iter = 5
  ))
  expect_identical(counter$passes, 2L)

  off <- testthat::with_mocked_bindings(
    suppressMessages(check_reference_records(
      sim$genotype, sim$parents, sim$ref_sibs,
      min_effective_markers = 10, max_iter = 5
    )),
    .static_cache_new = function() NULL,
    .package = test_pkg_name()
  )
  .expect_static_identical(on, off)
})

test_that("the second pass rebuilds exactly the bases whose parent genotypes changed", {
  withr::local_options(list(sibswift.h3_family_model = "r"))
  sim <- .static_fixture(n_snps = 120L, parent_error_rate = 0.5, seed = 17L)
  comp <- .static_components(sim)
  counts <- .static_counts()
  .static_count_bindings(counts)

  recorded <- new.env(parent = emptyenv())
  recorded$passes <- list()
  original <- .run_ref_sib_check
  testthat::local_mocked_bindings(
    .run_ref_sib_check = function(...) {
      dots <- list(...)
      recorded$passes[[length(recorded$passes) + 1L]] <- dots$parent_entries
      do.call(original, dots)
    },
    .package = test_pkg_name()
  )

  invisible(suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs,
    min_effective_markers = 10, max_iter = 5
  )))
  expect_length(recorded$passes, 2L)

  first <- recorded$passes[[1L]]
  second <- recorded$passes[[2L]]
  changed <- sum(vapply(names(first), function(family_id) {
    !identical(
      .static_family_value(family_id, first[[family_id]]),
      .static_family_value(family_id, second[[family_id]]),
      num.eq = FALSE, single.NA = FALSE
    )
  }, logical(1)))
  expect_gt(changed, 0L)

  expect_identical(
    counts$base,
    (length(comp$family_ids) + changed) * ncol(comp$genotype)
  )
  # The table is filled once per marker in the first pass and kept in the second.
  expect_identical(counts$fill, ncol(comp$genotype))
})

test_that("the leave-one-out cache reads the shared reference-sibling table bit for bit", {
  comp <- .static_components(.static_fixture())
  cache <- .static_cache_new()
  model <- .static_model(comp, cache)

  plain <- .ref_sib_loo_cache(
    parent_entries = comp$parent_entries,
    ref_sibs = comp$ref_sibs,
    family_ids = comp$family_ids,
    background_obs = model$background_obs,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination
  )
  shared <- .ref_sib_loo_cache(
    parent_entries = comp$parent_entries,
    ref_sibs = comp$ref_sibs,
    family_ids = comp$family_ids,
    background_obs = model$background_obs,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination,
    ref_sib_log_probability = cache$ref_sib_log_probability
  )
  .expect_static_identical(plain, shared)

  malformed <- cache$ref_sib_log_probability
  malformed[1L, 1L, 1L, 1L] <- NA_real_
  expect_error(
    .ref_sib_loo_cache(
      parent_entries = comp$parent_entries,
      ref_sibs = comp$ref_sibs,
      family_ids = comp$family_ids,
      background_obs = model$background_obs,
      error_rate = comp$error_rate,
      ref_sib_contamination = comp$ref_sib_contamination,
      ref_sib_log_probability = malformed
    ),
    "leave-one-out cache is malformed"
  )
})

test_that("the PSOCK dispatch closure does not carry the static cache", {
  comp <- .static_components(.static_fixture(n_snps = 40L))
  cache <- .static_cache_new()
  cache$sentinel <- "MUST-NOT-LEAVE-THE-MASTER"
  responsibility <- rep(1, nrow(comp$ref_sibs))
  names(responsibility) <- comp$ref_sibs$individual_id

  holder <- new.env(parent = emptyenv())
  holder$fun <- NULL
  testthat::local_mocked_bindings(
    .parallel_map = function(index, fun, n_cores, task_sizes = NULL,
                                  wrap = FALSE) {
      holder$fun <- fun
      lapply(index, fun)
    }
  )
  scores <- .ref_sib_loo_scores(
    genotype = comp$genotype,
    parent_entries = comp$parent_entries,
    ref_sibs = comp$ref_sibs,
    family_ids = comp$family_ids,
    responsibility = responsibility,
    population_af = comp$population_af,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination,
    n_cores = 2L,
    static_cache = cache
  )
  expect_false(is.null(holder$fun))

  restored <- unserialize(serialize(holder$fun, NULL, version = 3))
  context <- environment(restored)
  expect_setequal(
    ls(context, all.names = TRUE),
    c(
      "genotype", "ref_sibs", "family_ids", "responsibility",
      "weighted_ref_sibs", "unsupported", "model", "cache", "ref_sib_geno"
    )
  )
  expect_false(exists("static_cache", envir = context, inherits = FALSE))
  expect_false(exists("base_log_state", envir = context, inherits = FALSE))
  expect_false(any(vapply(
    ls(context, all.names = TRUE),
    function(name) identical(get(name, envir = context), cache),
    logical(1)
  )))
  expect_identical(parent.env(context), asNamespace(test_pkg_name()))
  .expect_static_identical(restored(1L), holder$fun(1L))
  expect_identical(
    names(scores),
    c("log_bf_matrix", "effective_marker_count", "peer_count", "parent_count")
  )
})
