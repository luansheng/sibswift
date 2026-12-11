testthat::skip_on_cran()

.screened_alternative_fixture <- function() {
  n_test <- 12L
  n_marker <- 40L
  test_ids <- paste0("T", seq_len(n_test))
  candidates <- data.frame(
    proposed_family_id = c("X1", "X2", "X3"),
    sire_id = c("S1", "S2", "S3"),
    dam_id = c("D1", "D2", "D3"),
    stringsAsFactors = FALSE
  )
  parent_ids <- unique(c(candidates$sire_id, candidates$dam_id))
  set.seed(1620)
  genotype <- matrix(
    sample(c(0, 1, 2, NA_real_), (length(parent_ids) + n_test) * n_marker,
           replace = TRUE, prob = c(0.3, 0.45, 0.2, 0.05)),
    nrow = length(parent_ids) + n_test,
    dimnames = list(c(parent_ids, test_ids), paste0("M", seq_len(n_marker)))
  )
  state <- .cross_state_new(test_ids, candidates$proposed_family_id, 2L)
  state$slot_candidate[, 1L] <- rep(c(1L, 2L, 3L), length.out = n_test)
  state$slot_candidate[, 2L] <- c(1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L, NA, NA, 1L, 2L)
  state <- .cross_calibrate_init_payload(state)
  model <- .relative_parent_model(
    stats::runif(n_marker, 0.2, 0.8), rep(0.01, n_marker)
  )
  base <- list(
    alternative_loglik = rep(c(-100, NA_real_, -90, -100), length.out = n_test),
    relationship = rep("U", n_test),
    family_id = rep(NA_character_, n_test)
  )
  list(
    candidates = candidates,
    state = state,
    genotype = genotype,
    test_ids = test_ids,
    model = model,
    base = base
  )
}

.screened_alternative_all_rows <- function(competition, cross, state, genotype,
                                           test_ids, model, base, calibration) {
  for (candidate in unique(as.vector(state$slot_candidate))) {
    if (is.na(candidate)) {
      next
    }
    alternative <- .cross_pair_alternative(
      competition$candidates[candidate, , drop = FALSE], genotype, test_ids,
      model, base
    )
    for (slot in seq_len(ncol(state$slot_candidate))) {
      rows <- which(state$slot_candidate[, slot] == candidate)
      for (field in c("loglik", "relationship", "family")) {
        state[[paste0("slot_alternative_", field)]][rows, slot] <-
          alternative[[field]][rows, 1L]
      }
    }
  }
  cross$state <- state
  cross$absolute_gate <- c(
    calibration, list(top = state$top_value, second = state$second_value)
  )
  competition$cross <- cross
  competition
}

.screened_competition <- function(fixture) {
  list(candidates = fixture$candidates, cross = list(state = fixture$state))
}

.screened_expect_same <- function(observed, expected) {
  testthat::expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE))
  testthat::expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
}

test_that("screened alternatives match full-cohort scoring bit for bit", {
  fixture <- .screened_alternative_fixture()
  expected <- .screened_alternative_all_rows(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  observed <- .cross_calibrate_screened(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  .screened_expect_same(observed, expected)

  fixture$state$slot_candidate[, ] <- NA_integer_
  expected_empty <- .screened_alternative_all_rows(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  observed_empty <- .cross_calibrate_screened(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  .screened_expect_same(observed_empty, expected_empty)
})

test_that("screened alternatives only evaluate rows retained by each candidate", {
  fixture <- .screened_alternative_fixture()
  expected <- .screened_alternative_all_rows(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  original <- .cross_pair_alternative
  calls <- integer()
  testthat::local_mocked_bindings(
    .cross_pair_alternative = function(candidates, genotype, test_ids, model,
                                       base, evaluate = NULL) {
      calls <<- c(calls, length(test_ids))
      original(candidates, genotype, test_ids, model, base, evaluate)
    },
    .package = test_pkg_name()
  )
  observed <- .cross_calibrate_screened(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  .screened_expect_same(observed, expected)
  testthat::expect_identical(sum(calls), 19L)
  testthat::expect_true(all(calls <= 7L))

  fixture$state$slot_candidate[, ] <- NA_integer_
  expected_empty <- .screened_alternative_all_rows(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  calls <- integer()
  observed_empty <- .cross_calibrate_screened(
    .screened_competition(fixture), list(), fixture$state,
    fixture$genotype, fixture$test_ids, fixture$model, fixture$base, list()
  )
  testthat::expect_identical(calls, integer())
  .screened_expect_same(observed_empty, expected_empty)
})
