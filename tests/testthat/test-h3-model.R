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
# Dispatch is static: the native symbol and a safe build are required; the
# numerical comparisons below are the acceptance evidence. `matprod` is tested
# as a numerical input, not as a dispatch condition. On a standard target, a
# missing symbol or unsafe build fails these tests rather than skipping them.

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
  h3_test_require()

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
      ordinary <- h3_test_build(fixture, backend, cache = NULL)
      expect_identical(ordinary$status[[backend]], 1L, info = info)
      expect_identical(ordinary$status$fallback, 0L, info = info)
      expect_identical(ordinary$status$r, 0L, info = info)
      expect_h3_model_same(reference$model, ordinary$model)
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
    ordinary <- h3_test_build(fixture, backend, cache = NULL)
    expect_identical(ordinary$status[[backend]], 1L)
    expect_h3_model_same(reference$model, ordinary$model)
  }
})

test_that("the cold, hot, partial, re-hot and invalidated rebuilds match R", {
  h3_test_kernel()
  h3_test_require()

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

test_that("auto without a cache uses the native path and matches R", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 2L)
  reference <- h3_test_build(fixture, "r", cache = NULL)
  expect_identical(reference$status$r, 1L)
  for (backend in c("assembly", "full")) {
    kernel <- h3_test_build(fixture, backend, cache = NULL)
    expect_identical(kernel$status[[backend]], 1L, info = backend)
    expect_identical(kernel$status$fallback, 0L, info = backend)
    expect_identical(kernel$status$r, 0L, info = backend)
    expect_h3_model_same(reference$model, kernel$model)
  }
})

test_that("a zero-probability family raises the same condition on every path", {
  h3_test_kernel()
  h3_test_require()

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

# P13 is a fixed-order product with no BLAS call on either side: three double
# products per column, summed sequentially in extended precision. It must match
# the R reference `.child_emission_product()` byte for byte under every
# `matprod` value, and neither side may change when `matprod` changes. The last
# two cases make the summation order visible: a BLAS product that reorders or
# fuses the terms can round them differently.
h3_p13_cases <- function() {
  list(
    list(child = c(0.2, 0.3, 0.4), emission = .genotype_emission(0.03)),
    list(child = c(1 / 3, 1 / 3, 1 / 3), emission = .genotype_emission(0.001)),
    list(
      child = c(1, 2^-53, 2^-53),
      emission = matrix(
        c(1, 2^-53, 0, 0, 1, 2^-53, 2^-53, 0, 1), 3L, 3L
      )
    ),
    list(
      child = c(2^60, 1, -2^60),
      emission = matrix(
        c(1, -1, 2^-53, 2^-53, 1, -1, -1, 2^-53, 1), 3L, 3L
      )
    ),
    list(child = c(1, 1, 1), emission = .genotype_emission(0.03))
  )
}

test_that("P13 matches the R reference under every matprod value", {
  h3_test_kernel()
  h3_test_require()
  cases <- h3_p13_cases()
  run <- function(value) {
    withr::with_options(list(matprod = value), {
      lapply(cases, function(case) {
        list(
          reference = .child_emission_product(case$child, case$emission),
          kernel = .h3_primitive(9L, list(case$child, as.numeric(case$emission)))
        )
      })
    })
  }
  default <- run("default")
  internal <- run("internal")
  for (index in seq_along(cases)) {
    expect_h3_same(default[[index]]$reference, default[[index]]$kernel)
    expect_h3_same(internal[[index]]$reference, internal[[index]]$kernel)
    expect_h3_same(default[[index]]$kernel, internal[[index]]$kernel)
    expect_h3_same(default[[index]]$reference, internal[[index]]$reference)
  }
})

test_that("the full H3 stage dispatches under either matprod", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(4L, 3L, "two_parent", n_ref_sib = 2L)
  withr::local_options(list(matprod = "default"))
  default <- h3_test_build(fixture, "full", h3_test_cache())
  expect_identical(default$status$full, 1L)
  expect_identical(default$status$fallback, 0L)

  withr::with_options(list(matprod = "internal"), {
    internal <- h3_test_build(fixture, "full", h3_test_cache())
  })
  expect_identical(internal$status$full, 1L)
  expect_identical(internal$status$fallback, 0L)
  # Within one `matprod` value the R path and both native stages are byte
  # identical: no stage calls BLAS. The models are not compared across values,
  # because R prepares the shared input `background_obs` with `%*%` once and
  # passes the same vector to both paths.
  for (value in c("default", "internal")) {
    withr::with_options(list(matprod = value), {
      reference <- h3_test_build(fixture, "r", h3_test_cache())
      assembly <- h3_test_build(fixture, "assembly", h3_test_cache())
      full <- h3_test_build(fixture, "full", h3_test_cache())
    })
    expect_h3_model_same(reference$model, assembly$model)
    expect_h3_model_same(reference$model, full$model)
  }
})
