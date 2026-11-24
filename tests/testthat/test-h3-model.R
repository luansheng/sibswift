# T3 subset: the whole family-model build chain, comparing the R path and the
# kernel path bit for bit.
#
# Twelve configurations do one cold build, and another eight run the five-step
# chain "cold -> hot -> partial rebuild of a non-contiguous subset -> hot again
# -> whole-block invalidation". The nine output fields are compared at three
# levels -- structure, `identical(num.eq = FALSE, single.NA = FALSE)` and raw
# bytes -- with one cache snapshot compared after the partial rebuild and
# another after the whole-block invalidation.
#
# The pkgload state has no install step, so `src/install.libs.R` does not write
# a build record and the kernel is turned away at the qualification check. The
# few items that need the kernel write an identically shaped record into a
# temporary file in this file and point the option at it; when the machine is
# not a verified configuration the test skips as "this branch of the kernel is
# unavailable" and records that in the report -- unavailable is never counted
# as passing.

h3_model_grid <- function() {
  out <- list()
  for (structure in c("0P", "sire_only", "two_parent")) {
    for (n_family in c(1L, 4L)) {
      for (n_marker in c(2L, 7L)) {
        out[[length(out) + 1L]] <- list(
          structure = structure, n_family = n_family, n_marker = n_marker
        )
      }
    }
  }
  out
}

# One five-step chain, run once on each path: the inputs are identical and each
# path creates its own cache from scratch.
# nolint start: object_usage_linter. -- the h3_test_* helpers called here are
# defined in helper-h3.R, top-level functions outside test_that, so static
# analysis cannot see the fixtures.
h3_model_chain <- function(fixture, backend) {
  cache <- h3_test_cache()
  n_family <- length(fixture$family_ids)
  subset <- if (n_family >= 4L) c(1L, 3L) else if (n_family == 2L) 2L else 1L
  steps <- vector("list", 5L)

  # 1 Cold build: the cache is empty, so the base blocks and the reference-sibling table are
  #   all created in this pass.
  steps[[1L]] <- h3_test_build(fixture, backend, cache)
  # 2 Hot build: all keys match, so every family reads from the cache.
  steps[[2L]] <- h3_test_build(fixture, backend, cache)
  # 3 Partial rebuild of a non-contiguous subset: the axis is still the whole
  #   family axis; for non-0P structures the parent record of the first family
  #   in the subset is changed first, so this pass contains both "reused" and
  #   "recomputed" families.
  partial <- fixture
  target <- fixture$family_ids[[subset[[1L]]]]
  changed <- h3_test_change_parent(fixture, target)
  if (isTRUE(changed$changed)) {
    partial$parent_entries <- changed$parent_entries
  }
  steps[[3L]] <- h3_test_build(
    partial, backend, cache,
    family_ids = fixture$family_ids[subset], family_index = subset
  )
  # When the partial rebuild writes the recomputed families' base blocks back to
  # the cache it uses the position in the cache (`family_slot`), not the position
  # in the subset. Take a cache snapshot right here: a wrong slot shows up at
  # this step and need not wait for the next pass to read it out.
  cache_at_partial <- as.list(cache)
  # 4 Hot build once more: every family reads from the cache. If the partial
  #   rebuild wrote back to the wrong slot, this pass reads another family's base
  #   block and the model no longer matches the R path.
  steps[[4L]] <- h3_test_build(partial, backend, cache)
  # 5 Whole-block invalidation: change one marker's frequency, and both the base
  #   blocks and the reference-sibling table must be rebuilt in full.
  partial$population_af <- h3_test_change_frequency(fixture)
  steps[[5L]] <- h3_test_build(partial, backend, cache)
  list(
    steps = steps,
    cache_at_partial = cache_at_partial,
    cache = as.list(cache)
  )
}
# nolint end

test_that("a cold build through the kernel matches the R build byte for byte", {
  h3_test_kernel()
  record <- h3_test_record()
  testthat::skip_if(is.null(record), "no loaded shared object to record")
  withr::local_options(list(sibswift.h3_family_model_record = record))
  withr::defer(unlink(record))
  testthat::skip_if_not(
    h3_test_qualified(),
    "the kernel does not qualify on this build"
  )

  for (config in h3_model_grid()) {
    fixture <- h3_test_fixture(
      config$n_family, config$n_marker, config$structure, n_ref_sib = 2L
    )
    reference <- h3_test_build(fixture, "r", h3_test_cache())
    info <- paste(config$structure, config$n_family, config$n_marker)
    # Run both stages: stage one wires only P06/P07 into the kernel, stage two
    # wires P08-P16 in as well.
    for (backend in c("assembly", "full")) {
      kernel <- h3_test_build(fixture, backend, h3_test_cache())
      expect_identical(kernel$status[[backend]], 1L, info = info)
      expect_identical(kernel$status$fallback, 0L, info = info)
      expect_identical(kernel$status$r, 0L, info = info)
      expect_identical(
        kernel$status$builds,
        kernel$status$assembly + kernel$status$full +
          kernel$status$fallback + kernel$status$r,
        info = info
      )
      expect_h3_model_same(reference$model, kernel$model)
    }
  }

  # Configuration without reference siblings: the reference-sibling table is empty and the kernel
  # receives a zero-row matrix.
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 0L)
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  for (backend in c("assembly", "full")) {
    kernel <- h3_test_build(fixture, backend, h3_test_cache())
    expect_identical(kernel$status[[backend]], 1L)
    expect_h3_model_same(reference$model, kernel$model)
  }
})

test_that("the cold, hot, partial, re-hot and invalidated rebuilds match R", {
  h3_test_kernel()
  record <- h3_test_record()
  testthat::skip_if(is.null(record), "no loaded shared object to record")
  withr::local_options(list(sibswift.h3_family_model_record = record))
  withr::defer(unlink(record))
  testthat::skip_if_not(
    h3_test_qualified(),
    "the kernel does not qualify on this build"
  )

  for (structure in c("0P", "two_parent")) {
    for (n_family in c(2L, 4L)) {
      for (n_marker in c(2L, 7L)) {
        fixture <- h3_test_fixture(
          n_family, n_marker, structure, n_ref_sib = 2L
        )
        reference <- h3_model_chain(fixture, "r")
        info <- paste(structure, n_family, n_marker)
        for (backend in c("assembly", "full")) {
          kernel <- h3_model_chain(fixture, backend)
          for (step in seq_along(reference$steps)) {
            expect_identical(kernel$steps[[step]]$status[[backend]], 1L,
                             info = paste(info, backend, "step", step))
            expect_identical(kernel$steps[[step]]$status$fallback, 0L,
                             info = paste(info, backend, "step", step))
            expect_h3_model_same(
              reference$steps[[step]]$model, kernel$steps[[step]]$model
            )
          }
          expect_h3_same(reference$cache_at_partial, kernel$cache_at_partial)
          expect_h3_same(reference$cache, kernel$cache)
        }
      }
    }
  }
})

test_that("a declined kernel leaves the model exactly as the R path builds it", {
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 2L)
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  declined <- h3_test_build(fixture, "turbo", h3_test_cache())
  expect_identical(declined$status$r, 1L)
  expect_identical(declined$status$assembly, 0L)
  expect_identical(declined$status$full, 0L)
  expect_true(any(grepl("unknown value", declined$status$reasons)))
  expect_h3_model_same(reference$model, declined$model)
})

test_that("a zero-probability family raises the same condition on every path", {
  h3_test_kernel()
  record <- h3_test_record()
  testthat::skip_if(is.null(record), "no loaded shared object to record")
  withr::local_options(list(sibswift.h3_family_model_record = record))
  withr::defer(unlink(record))
  testthat::skip_if_not(
    h3_test_qualified(),
    "the kernel does not qualify on this build"
  )

  # With the error rate and the contamination term both zeroed, an observation in
  # the fixture that violates Mendelian inheritance really has probability zero:
  # all three paths must stop at the same family and the same marker, with the
  # same condition class and the same message word for word.
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 2L)
  fixture$error_rate[] <- 0
  fixture$ref_sib_contamination <- 0
  run <- function(backend) {
    error <- tryCatch(
      h3_test_build(fixture, backend, h3_test_cache()),
      error = function(e) e
    )
    list(error = error, status = .h3_status())
  }
  reference <- run("r")
  expect_true(inherits(reference$error, "error"))
  # The R path records this build as R before entering the per-marker loop; the
  # two kernel stages only record the path counters after the loop finishes, in
  # `.h3_finish()`, so when the loop errors out only the build count is
  # recorded.
  expect_identical(reference$status$builds, 1L)
  expect_identical(reference$status$r, 1L)
  for (backend in c("assembly", "full")) {
    kernel <- run(backend)
    expect_true(inherits(kernel$error, "error"), info = backend)
    expect_identical(class(kernel$error), class(reference$error), info = backend)
    expect_identical(
      conditionMessage(kernel$error),
      conditionMessage(reference$error),
      info = backend
    )
    expect_identical(kernel$status$builds, 1L, info = backend)
    expect_identical(kernel$status$assembly, 0L, info = backend)
    expect_identical(kernel$status$full, 0L, info = backend)
    expect_identical(kernel$status$fallback, 0L, info = backend)
    expect_identical(kernel$status$r, 0L, info = backend)
  }
})

# The qualification boundary of stage two. `matprod` decides which BLAS routine
# `%*%` takes, whereas P13 in the kernel is a fixed `dgemv("T")`; if it were
# checked once at the start of a build and never re-read, then changing this
# option after qualification would let the kernel keep publishing predictions
# that differ from the current R path (final review R96-1). The first two cases
# below pin the two re-reads -- before entering the kernel and after the kernel
# returns -- and the third runs a complete build and checks the result, the
# reasons and the counters.
# nolint start: object_usage_linter. -- the h3_test_* helpers called here are
# defined in helper-h3.R, top-level functions outside test_that, so static
# analysis cannot see the fixtures.
# The handle is built under the entry conditions of the reference check cache path (only
# `cache_active = TRUE` lets stage two through) while the block call passes
# `cache_active = FALSE`: the fixture is a cold build with no family to hit, and
# the production loop in that situation also fills no cache content into the
# base block, so the two values actually do the same thing here.
h3_matprod_setup <- function() {
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 2L)
  list(
    fixture = fixture,
    transmission = .transmission_array(),
    allowed = .ec_probability_setup(
      TRUE, fixture$family_ids, colnames(fixture$genotype)
    )$allowed_grid
  )
}

h3_matprod_begin <- function(setup) {
  fixture <- setup$fixture
  .h3_begin(
    parent_entries = fixture$parent_entries,
    family_ids = fixture$family_ids,
    n_marker = ncol(fixture$genotype),
    ref_sib_geno = attr(fixture$ref_sib_table, "geno"),
    ref_sib_table = fixture$ref_sib_table,
    ref_sib_index_by_family = lapply(fixture$family_ids, function(id) {
      which(fixture$ref_sib_table$family_id == id)
    }),
    reuse_family = NULL,
    cache_active = TRUE,
    transmission = setup$transmission,
    allowed_grid = setup$allowed
  )
}

h3_matprod_block <- function(setup, handle, marker = 1L) {
  fixture <- setup$fixture
  prior <- .hwe_probs(fixture$population_af[[marker]])
  emission <- .genotype_emission(fixture$error_rate[[marker]])
  background <- as.numeric(prior %*% emission)
  ref_sib <- .static_ref_sib_fill(
    setup$transmission, emission, background, fixture$ref_sib_contamination
  )
  .h3_marker_block(
    handle, marker, prior, emission, background, ref_sib,
    cache_active = FALSE, static_cache = NULL, family_slot = NULL,
    record_log_bf = stats::setNames(
      numeric(length(fixture$family_ids)), fixture$family_ids
    )
  )
}
# nolint end

test_that("a full block is refused when matprod changes after qualification", {
  h3_test_kernel()
  record <- h3_test_record()
  testthat::skip_if(is.null(record), "no loaded shared object to record")
  withr::local_options(list(
    sibswift.h3_family_model_record = record,
    sibswift.h3_family_model = "full",
    matprod = "default"
  ))
  withr::defer(unlink(record))
  testthat::skip_if_not(
    h3_test_qualified(),
    "the kernel does not qualify on this build"
  )
  setup <- h3_matprod_setup()

  # Control: with the configuration unchanged, the same handle publishes the
  # stage-two block and records full.
  .h3_reset()
  handle <- h3_matprod_begin(setup)
  expect_true(handle$active)
  expect_identical(handle$stage, 2L)
  expect_false(is.null(h3_matprod_block(setup, handle)))
  .h3_finish(handle)
  status <- .h3_status()
  expect_identical(status$full, 1L)
  expect_identical(status$fallback, 0L)
  expect_null(status$reasons)

  # Change `matprod` after qualification: the block must not be entered and this
  # stage must not record full.
  .h3_reset()
  handle <- h3_matprod_begin(setup)
  expect_true(handle$active)
  options(matprod = "internal")
  expect_null(h3_matprod_block(setup, handle))
  expect_false(isTRUE(handle$active))
  .h3_finish(handle)
  status <- .h3_status()
  expect_identical(status$builds, 1L)
  expect_identical(status$assembly, 0L)
  expect_identical(status$full, 0L)
  expect_identical(status$fallback, 1L)
  expect_identical(status$r, 0L)
  expect_true(any(grepl("was not entered", status$reasons, fixed = TRUE)))

  # Once the configuration is restored, a new build goes through the kernel as
  # usual: a refusal does not mean "this path never uses the kernel again".
  options(matprod = "default")
  .h3_reset()
  handle <- h3_matprod_begin(setup)
  expect_true(handle$active)
  expect_false(is.null(h3_matprod_block(setup, handle)))
  .h3_finish(handle)
  status <- .h3_status()
  expect_identical(status$full, 1L)
  expect_identical(status$fallback, 0L)
})

test_that("the full block boundary re-reads matprod after the kernel returns", {
  h3_test_kernel()
  record <- h3_test_record()
  testthat::skip_if(is.null(record), "no loaded shared object to record")
  withr::local_options(list(
    sibswift.h3_family_model_record = record,
    sibswift.h3_family_model = "full",
    matprod = "default"
  ))
  withr::defer(unlink(record))
  testthat::skip_if_not(
    h3_test_qualified(),
    "the kernel does not qualify on this build"
  )
  setup <- h3_matprod_setup()

  .h3_reset()
  handle <- h3_matprod_begin(setup)
  expect_true(handle$active)
  # The two reads return different values: at entry it is still the qualified
  # one, and after the kernel returns it is not. A real R session is
  # single-threaded and the option does not change inside .Call by itself; the
  # reader is replaced here only so the "read once more after the kernel
  # returns" branch is reached deterministically.
  reads <- 0L
  changing <- function() {
    reads <<- reads + 1L
    if (reads == 1L) "default" else "internal"
  }
  testthat::local_mocked_bindings(
    .h3_matprod = changing, .package = test_pkg_name()
  )
  expect_null(h3_matprod_block(setup, handle))
  expect_identical(reads, 2L)
  expect_false(isTRUE(handle$active))
  .h3_finish(handle)
  status <- .h3_status()
  expect_identical(status$full, 0L)
  expect_identical(status$fallback, 1L)
  expect_true(any(grepl("was discarded", status$reasons, fixed = TRUE)))
})

test_that("a mid-build matprod change falls back to the R build under that option", {
  h3_test_kernel()
  record <- h3_test_record()
  testthat::skip_if(is.null(record), "no loaded shared object to record")
  withr::local_options(list(
    sibswift.h3_family_model_record = record,
    matprod = "default"
  ))
  withr::defer(unlink(record))
  testthat::skip_if_not(
    h3_test_qualified(),
    "the kernel does not qualify on this build"
  )

  fixture <- h3_test_fixture(4L, 3L, "two_parent", n_ref_sib = 2L)
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  options(matprod = "internal")
  reference_internal <- h3_test_build(fixture, "r", h3_test_cache())
  options(matprod = "default")

  # Really qualified at the start of the build, with the option changed only
  # after it returns: the same shape as the final review's probe-midbuild.
  original <- .h3_begin
  changed <- function(...) {
    handle <- original(...)
    options(matprod = "internal")
    handle
  }
  run_changed <- function() {
    testthat::local_mocked_bindings(
      .h3_begin = changed, .package = test_pkg_name()
    )
    h3_test_build(fixture, "full", h3_test_cache())
  }
  fell_back <- run_changed()

  expect_identical(fell_back$status$builds, 1L)
  expect_identical(fell_back$status$assembly, 0L)
  expect_identical(fell_back$status$full, 0L)
  expect_identical(fell_back$status$fallback, 1L)
  expect_identical(fell_back$status$r, 0L)
  expect_true(any(grepl("was not entered", fell_back$status$reasons,
                        fixed = TRUE)))
  # After dropping the kernel's block, the whole model must be the bit-for-bit
  # result of the original R path under the current option.
  expect_h3_model_same(reference_internal$model, fell_back$model)

  # After restoring the configuration, a new build goes through the kernel again
  # and the model returns to the original R result under the default option.
  options(matprod = "default")
  restored <- h3_test_build(fixture, "full", h3_test_cache())
  expect_identical(restored$status$full, 1L)
  expect_identical(restored$status$fallback, 0L)
  expect_h3_model_same(reference$model, restored$model)
})
