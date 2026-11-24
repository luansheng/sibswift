# ============================================================================
# test-ref_check-parent-index-residency.R -- CR-A A1: the paired index is built
# per candidate, never for the whole candidate table
#
# `.score_parent_candidates()` encodes each parent genotype once per
# individual (`.parent_candidate_codes()`) and then merges the two sides
# for the candidate being scored. The merge must happen at the point of use:
# building `sire + 4L * (dam - 1L)` for every candidate row up front would keep
# one integer vector of `n_marker` per candidate alive in the scoring frame --
# `rows * markers * 4` bytes, which at a legal 10,000 x 100,000 request is
# several GiB in every worker, far past the resource boundary of the project.
#
# The claim this file pins: at the moment the first candidate is scored, the
# live integer data added by the scoring call is well below one full grid.
# The check is a memory measurement rather than a value comparison: the values
# of a precomputed grid are correct, so comparing them cannot catch this.
# Measured with this file: 82,989,640 bytes before the fix (79.1 MiB, the
# assertion fails) and 4,897,888 bytes after (4.67 MiB, it passes).
# The reviewer's independent check-memory.R measures the grid itself rather
# than live data -- 3,904 vectors, 159,423,744 raw bytes (152.04 MiB), process
# RSS 289 MB on the rejected head -- and points at the same split.
# ============================================================================

.ri_fixture <- function(n_sire = 61L, n_dam = 64L, n_marker = 5000L) {
  sire_ids <- paste0("S", seq_len(n_sire))
  dam_ids <- paste0("D", seq_len(n_dam))
  ids <- c(sire_ids, dam_ids, "C1")
  genotype <- outer(seq_along(ids), seq_len(n_marker), function(i, m) {
    (i + m) %% 3L
  })
  storage.mode(genotype) <- "double"
  dimnames(genotype) <- list(ids, paste0("M", seq_len(n_marker)))
  sire_pool <- setNames(lapply(sire_ids, function(id) genotype[id, ]), sire_ids)
  dam_pool <- setNames(lapply(dam_ids, function(id) genotype[id, ]), dam_ids)
  list(
    genotype = genotype,
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    n_marker = n_marker,
    parent = list(
      family_id = "F1",
      sire_id = sire_ids[[1L]],
      dam_id = dam_ids[[1L]],
      sire_geno = sire_pool[[1L]],
      dam_geno = dam_pool[[1L]]
    ),
    population_af = rep(0.35, n_marker),
    error_rate = rep(0.001, n_marker)
  )
}

test_that("the paired index is built per candidate, not for the whole table", {
  fixture <- .ri_fixture()
  spec <- .bundle_state_spec(
    fixture$genotype, "C1", 1,
    fixture$population_af, fixture$error_rate,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L
  )
  control <- list(
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = 0.05,
    max_parent_pairs = 10000L
  )

  captured <- new.env(parent = emptyenv())
  original <- .candidate_from_cache
  observe <- function(cache, spec, sire_geno, dam_geno,
                      state_background = NULL, trusted = FALSE,
                      parent_index = NULL, support = TRUE,
                      reduced = NULL) {
    # The scoring frame is two closures up now that candidates are scored in
    # bounded batches: the inner `lapply` was created inside the per-batch
    # closure. Walk the enclosing chain rather than assume a fixed depth.
    candidates <- get("candidates", parent.frame(), inherits = TRUE)
    captured$rows <- nrow(candidates$table)
    # A full collection first: only what the scoring frame still references
    # counts as resident.
    captured$live_cells <- gc()["Vcells", "used"]
    # The same candidate computed without a supplied index: the function
    # encodes both sides itself. The two must be strictly identical.
    captured$on_demand <- original(
      cache = cache, spec = spec,
      sire_geno = sire_geno, dam_geno = dam_geno,
      state_background = state_background, trusted = trusted,
      support = support
    )
    captured$supplied <- original(
      cache = cache, spec = spec,
      sire_geno = sire_geno, dam_geno = dam_geno,
      state_background = state_background, trusted = trusted,
      parent_index = parent_index, support = support
    )
    stop(structure(
      list(message = "captured the first candidate", call = NULL),
      class = c("ri_residency_capture", "error", "condition")
    ))
  }
  testthat::local_mocked_bindings(
    .candidate_from_cache = observe, .package = test_pkg_name()
  )
  gc(reset = TRUE)
  cells_before <- gc()["Vcells", "used"]
  tryCatch(
    .score_parent_candidates(
      fixture$genotype, fixture$parent, spec,
      fixture$sire_pool, fixture$dam_pool, control
    ),
    ri_residency_capture = function(e) invisible(NULL)
  )

  expect_identical(captured$rows, 3904L)
  live_bytes <- (captured$live_cells - cells_before) * 8
  grid_bytes <- captured$rows * fixture$n_marker * 4
  # The whole grid = 3,904 x 5,000 x 4 = 74.5 MiB; the per-individual encoded
  # vectors for both sides are about 4.8 MiB.
  # Use half the grid as the bound: index generation must also be blocked (no
  # block exceeds half the grid).
  expect_lt(live_bytes, grid_bytes / 2)
  expect_true(identical(
    captured$supplied, captured$on_demand,
    num.eq = FALSE, single.NA = FALSE
  ))
})
