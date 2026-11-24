# ============================================================================
# test-ref_check-0p-state-background.R -- H6-3: one state background per family
# grid in the provisional parent search
#
# `.search_0p_family()` scores every candidate pair of a family without
# registered parents by calling `.candidate_from_cache()`. That function
# builds the state background
#   state_background[i] = sum(weighted_background[!state[i, ]])
# whenever it is not given the vector, and both `spec$state` and
# `spec$weighted_background` are fixed for the whole grid of one family. The
# search now computes the vector once and passes it to every candidate.
#
# The claim this file has to pin: every candidate receives a vector, the vector
# is the one the candidate would have built for itself, and the search row is
# bitwise the row it was before. The same call is also run with the vector
# deliberately shifted, to show the argument is read at all.
#
# Comparison rule: identical(x, y, num.eq = FALSE, single.NA = FALSE).
# ============================================================================

.sb_strict <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

# Five families, one of which is handed no registered parents: it becomes the
# 0P family the search runs on, and the other four supply the candidate pools.
.sb_fixture <- function(seed = 20262L, n_markers = 120L) {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 5L,
    n_snps = n_markers,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 3L,
    n_unknown = 0L,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  ))
  parents <- sim$parents
  zero_p <- parents$family_id[[1L]]
  parents$sire_id[parents$family_id == zero_p] <- NA_character_
  parents$dam_id[parents$family_id == zero_p] <- NA_character_
  list(
    genotype = sim$genotype,
    parent_entries = .normalize_parents(parents, sim$genotype),
    ref_sibs = .prepare_ref_sibs(sim$ref_sibs, sim$genotype),
    zero_p = zero_p
  )
}

.sb_search <- function(fixture) {
  .search_0p_parents(
    genotype = fixture$genotype,
    parent_entries = fixture$parent_entries,
    ref_sibs = fixture$ref_sibs,
    population_af = rep(0.5, ncol(fixture$genotype)),
    error_rate = rep(0.05, ncol(fixture$genotype)),
    ref_sib_contamination = 0.05,
    ref_sib_mislabel_prior = 0.05,
    max_parent_pairs = 10000L,
    max_bundle_states = 4096L,
    n_cores = 1L
  )
}

test_that("every candidate in the grid receives the same state background", {
  fixture <- .sb_fixture()
  reference <- .sb_search(fixture)
  expect_identical(reference$family_id, fixture$zero_p)
  expect_gt(reference$n_examined, 1L)

  original <- .candidate_from_cache
  seen <- list()
  probe <- function(cache, spec, sire_geno, dam_geno,
                    state_background = NULL, ...) {
    on_demand <- original(cache, spec, sire_geno, dam_geno,
                          state_background = NULL)
    supplied <- original(cache, spec, sire_geno, dam_geno,
                         state_background = state_background)
    # The expression the candidate runs when it is not given the vector,
    # written out here as an independent oracle.
    expected <- vapply(seq_len(nrow(spec$state)), function(state_index) {
      sum(spec$weighted_background[!spec$state[state_index, ]])
    }, numeric(1))
    record <- list(
      null = is.null(state_background),
      matches_on_demand = .sb_strict(supplied, on_demand),
      matches_oracle = .sb_strict(state_background, expected)
    )
    if (length(seen) == 0L) {
      # The argument has to be load-bearing: a background moved by one must
      # move the candidate's log-likelihood.
      shifted <- original(cache, spec, sire_geno, dam_geno,
                          state_background = state_background + 1)
      record$shift_changes <- !.sb_strict(shifted$loglik, supplied$loglik)
    }
    seen[[length(seen) + 1L]] <<- record
    supplied
  }
  testthat::local_mocked_bindings(.candidate_from_cache = probe)
  observed <- .sb_search(fixture)

  expect_identical(length(seen), reference$n_examined)
  expect_false(any(vapply(seen, function(x) x$null, logical(1))))
  expect_true(all(vapply(seen, function(x) x$matches_oracle, logical(1))))
  expect_true(all(vapply(seen, function(x) x$matches_on_demand, logical(1))))
  expect_true(seen[[1L]]$shift_changes)
  expect_true(.sb_strict(observed, reference))
})
