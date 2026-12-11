testthat::skip_on_cran()
if (nzchar(Sys.getenv("R_COVR"))) {
  testthat::skip("Heavy stress suite; run in full under R CMD check")
}

.legacy_cross_state_slots <- function(state, index, block_ids, scored) {
  n_test <- length(state$test_ids)
  slots <- state$top_k
  x_ids <- state$x_ids
  log_bf <- scored$log_bf
  ranking_score <- if (is.null(scored$ranking_score)) log_bf else scored$ranking_score
  loglik <- scored$loglik
  effective <- scored$effective
  relationship_effective <- scored$relationship_effective
  conflict <- scored$conflict
  conflict_effective <- scored$conflict_effective
  slot_candidate <- state$slot_candidate
  slot_score <- state$slot_score
  slot_log_bf <- state$slot_log_bf
  slot_loglik <- state$slot_loglik
  slot_conflict <- state$slot_conflict
  slot_effective <- state$slot_effective
  slot_relationship_effective <- state$slot_relationship_effective
  slot_conflict_effective <- state$slot_conflict_effective
  n_filled <- state$n_filled

  for (row in seq_len(n_test)) {
    keep <- which(!is.na(slot_candidate[row, ]))
    scores <- c(slot_score[row, keep], ranking_score[row, ])
    ids <- c(x_ids[slot_candidate[row, keep]], block_ids)
    order_index <- .rank_family_indices(scores, ids)
    keep_n <- min(slots, length(order_index))
    position <- order_index[seq_len(keep_n)]
    candidates <- c(slot_candidate[row, keep], index)
    candidate_index <- candidates[position]
    candidate_score <- c(
      slot_score[row, keep], ranking_score[row, ] + state$score_offset
    )[position]
    candidate_log_bf <- c(slot_log_bf[row, keep], log_bf[row, ])[position]
    candidate_loglik <- c(slot_loglik[row, keep], loglik[row, ])[position]
    block_conflict <- if (is.null(conflict)) {
      rep(NA_real_, length(index))
    } else {
      conflict[row, ]
    }
    block_conflict_effective <- if (is.null(conflict_effective)) {
      rep(NA_integer_, length(index))
    } else {
      conflict_effective[row, ]
    }
    candidate_conflict <- c(slot_conflict[row, keep], block_conflict)[position]
    candidate_effective <- c(slot_effective[row, keep], effective[row, ])[position]
    candidate_rel_effective <- c(
      slot_relationship_effective[row, keep], relationship_effective[row, ]
    )[position]
    candidate_conflict_effective <- c(
      slot_conflict_effective[row, keep], block_conflict_effective
    )[position]

    empty <- seq_len(slots)
    slot_candidate[row, empty] <- NA_integer_
    slot_score[row, empty] <- NA_real_
    slot_log_bf[row, empty] <- NA_real_
    slot_loglik[row, empty] <- NA_real_
    slot_conflict[row, empty] <- NA_real_
    slot_effective[row, empty] <- NA_integer_
    slot_relationship_effective[row, empty] <- NA_integer_
    slot_conflict_effective[row, empty] <- NA_integer_
    if (keep_n > 0L) {
      filled <- seq_len(keep_n)
      slot_candidate[row, filled] <- candidate_index
      slot_score[row, filled] <- candidate_score
      slot_log_bf[row, filled] <- candidate_log_bf
      slot_loglik[row, filled] <- candidate_loglik
      slot_conflict[row, filled] <- candidate_conflict
      slot_effective[row, filled] <- candidate_effective
      slot_relationship_effective[row, filled] <- candidate_rel_effective
      slot_conflict_effective[row, filled] <- candidate_conflict_effective
    }
    n_filled[[row]] <- keep_n
    summary <- .column_top_second(log_bf[row, ])
    state$n_valid[[row]] <- state$n_valid[[row]] + summary$n_valid
    finite <- log_bf[row, ]
    finite <- finite[is.finite(finite)]
    if (length(finite) > 0L) {
      state$finite_max[[row]] <- max(state$finite_max[[row]], finite)
    }
  }

  state$slot_candidate <- slot_candidate
  state$slot_score <- slot_score
  state$slot_log_bf <- slot_log_bf
  state$slot_loglik <- slot_loglik
  state$slot_conflict <- slot_conflict
  state$slot_effective <- slot_effective
  state$slot_relationship_effective <- slot_relationship_effective
  state$slot_conflict_effective <- slot_conflict_effective
  state$n_filled <- n_filled
  state
}

.legacy_cross_gate_fields <- function(previous, state, index, alternative) {
  for (field in c("loglik", "relationship", "family")) {
    key <- paste0("slot_alternative_", field)
    payload <- previous[[key]]
    for (row in seq_along(state$test_ids)) {
      selected <- state$slot_candidate[row, ]
      local <- match(selected, index)
      old <- match(selected, previous$slot_candidate[row, ])
      present <- which(!is.na(selected))
      payload[row, ] <- NA
      from_old <- present[is.na(local[present])]
      from_block <- present[!is.na(local[present])]
      payload[row, from_old] <- previous[[key]][cbind(row, old[from_old])]
      payload[row, from_block] <- alternative[[field]][cbind(row, local[from_block])]
    }
    state[[key]] <- payload
  }
  state
}

.cross_absorb_fixture <- function(n_test, index, seed, conflict = TRUE, ranking = TRUE) {
  set.seed(seed)
  n_block <- length(index)
  numeric_matrix <- function() {
    matrix(
      sample(c(-Inf, -3, -1, 0, 1, 2, Inf, NA, NaN), n_test * n_block, replace = TRUE),
      n_test, n_block
    )
  }
  integer_matrix <- function() {
    matrix(
      sample(c(NA_integer_, 0:20), n_test * n_block, replace = TRUE),
      n_test, n_block
    )
  }
  log_bf <- numeric_matrix()
  list(
    log_bf = log_bf,
    ranking_score = if (ranking) numeric_matrix() else NULL,
    loglik = numeric_matrix(),
    effective = integer_matrix(),
    relationship_effective = integer_matrix(),
    conflict = if (conflict) numeric_matrix() else NULL,
    conflict_effective = if (conflict) integer_matrix() else NULL,
    paternal_half_sib_loglik = numeric_matrix(),
    maternal_half_sib_loglik = numeric_matrix()
  )
}

test_that("vectorized slot absorption matches the legacy implementation", {
  test_ids <- paste0("T", seq_len(17L))
  x_ids <- c("X2", "X1", "X10", "A", "A", "\u00e9", "e\u0301")
  blocks <- list(c(2L, 5L, 1L), c(7L, 3L, 6L), integer())
  for (top_k in c(0L, 1L, 3L, 5L)) {
    expected <- .cross_state_new(test_ids, x_ids, top_k, score_offset = 0.25)
    actual <- expected
    for (block in seq_along(blocks)) {
      index <- blocks[[block]]
      scored <- .cross_absorb_fixture(
        length(test_ids), index, seed = 1600 + block,
        conflict = block != 2L, ranking = block != 2L
      )
      expected <- .legacy_cross_state_slots(expected, index, x_ids[index], scored)
      actual <- .cross_state_absorb_slots(actual, index, x_ids[index], scored)
      expect_true(identical(actual, expected, num.eq = FALSE, single.NA = FALSE))
      expect_identical(
        serialize(actual, NULL, version = 2L),
        serialize(expected, NULL, version = 2L)
      )
    }
  }
})

test_that("out-of-range candidates retain their missing-ID semantics", {
  x_ids <- c("X1", "X2", "X3")
  index <- seq_len(5L)
  state <- .cross_state_new(paste0("T", seq_len(7L)), x_ids, 3L)
  scored <- .cross_absorb_fixture(7L, index, seed = 1609)
  expected <- .legacy_cross_state_slots(state, index, x_ids[index], scored)
  actual <- .cross_state_absorb_slots(state, index, x_ids[index], scored)
  expect_true(identical(actual, expected, num.eq = FALSE, single.NA = FALSE))
  expect_identical(
    serialize(actual, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
  expect_true(all(actual$slot_candidate <= length(x_ids), na.rm = TRUE))
})

test_that("native top-k rejects a family-ID matrix with mismatched dimensions", {
  scores <- matrix(as.numeric(1:6), 2L, 3L)
  ids <- matrix("X", 1L, 3L)
  expect_error(
    .topk_indices_cpp(scores, ids, 2L),
    "same dimensions as score",
    fixed = TRUE
  )
})

test_that("native top-k preserves signed zero and duplicate-ID column order", {
  scores <- matrix(c(0, -0, 0, -0, 1, 1), 2L, 3L, byrow = TRUE)
  ids <- matrix(c("A", "A", "B", "A", "A", "B"), 2L, 3L, byrow = TRUE)
  ordered <- lapply(seq_len(2L), function(row) {
    .rank_family_indices(scores[row, ], ids[row, ])
  })
  expected_index <- t(vapply(ordered, identity, integer(3L)))
  expected_score <- t(vapply(seq_len(2L), function(row) {
    scores[row, ordered[[row]]]
  }, numeric(3L)))
  ranked <- .topk_indices_cpp(scores, ids, 3L)
  expect_identical(ranked$family_index, expected_index)
  expect_identical(ranked$score, expected_score)
})

test_that("non-scalar score offsets match the legacy recycling rule", {
  test_ids <- paste0("T", seq_len(17L))
  x_ids <- c("X1", "X2", "X3", "X4")
  index <- c(2L, 4L, 1L)
  state <- .cross_state_new(
    test_ids, x_ids, 3L, score_offset = seq_len(3L * length(test_ids))
  )
  scored <- .cross_absorb_fixture(length(test_ids), index, seed = 1611)
  expected <- .legacy_cross_state_slots(state, index, x_ids[index], scored)
  actual <- .cross_state_absorb_slots(state, index, x_ids[index], scored)
  expect_true(identical(actual, expected, num.eq = FALSE, single.NA = FALSE))
  expect_identical(
    serialize(actual, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
})

test_that("gate absorption preserves retained and block alternatives", {
  test_ids <- paste0("T", seq_len(4L))
  x_ids <- c("OLD", "NEW1", "NEW2", "NEW3")
  previous <- list(
    log_bf = matrix(c(100, 100, 1, -Inf), 4L, 1L),
    loglik = matrix(c(100, 100, 1, -Inf), 4L, 1L),
    effective = matrix(10L, 4L, 1L),
    relationship_effective = matrix(10L, 4L, 1L),
    conflict = matrix(0, 4L, 1L),
    conflict_effective = matrix(10L, 4L, 1L),
    paternal_half_sib_loglik = matrix(0, 4L, 1L),
    maternal_half_sib_loglik = matrix(0, 4L, 1L)
  )
  state <- .cross_state_absorb(.cross_state_new(test_ids, x_ids, 2L), 1L, "OLD", previous)
  state <- .cross_calibrate_init_payload(state)
  state$slot_alternative_loglik[, ] <- -1000
  state$slot_alternative_relationship[, ] <- "OLD_REL"
  state$slot_alternative_family[, ] <- "OLD_FAMILY"

  scored <- list(
    log_bf = cbind(c(1, 1, 2, NA), c(0, 1, 3, NA)),
    loglik = cbind(c(1, 1, 2, NA), c(0, 1, 3, NA)),
    effective = matrix(10L, 4L, 2L),
    relationship_effective = matrix(10L, 4L, 2L),
    conflict = matrix(0, 4L, 2L),
    conflict_effective = matrix(10L, 4L, 2L),
    paternal_half_sib_loglik = matrix(0, 4L, 2L),
    maternal_half_sib_loglik = matrix(0, 4L, 2L)
  )
  alternative <- list(
    loglik = cbind(c(-50, -51, -52, -53), c(-60, -61, -62, -63)),
    relationship = matrix("NEW_REL", 4L, 2L),
    family = matrix("NEW_FAMILY", 4L, 2L)
  )
  index <- 2:3
  actual <- .cross_gate_absorb(state, index, x_ids[index], scored, alternative)
  merged <- .cross_state_absorb(state, index, x_ids[index], scored)
  expected <- .legacy_cross_gate_fields(state, merged, index, alternative)
  expect_true(identical(actual, expected, num.eq = FALSE, single.NA = FALSE))
  expect_identical(actual$slot_alternative_loglik[1L, 1L], -1000)
  expect_identical(actual$slot_alternative_loglik[2L, 1L], -1000)
  expect_identical(actual$slot_alternative_loglik[3L, 1L], -62)
  expect_identical(actual$slot_alternative_relationship[2L, 1L], "OLD_REL")
  expect_identical(actual$slot_alternative_family[3L, 1L], "NEW_FAMILY")
})

test_that("slot absorption preserves an empty test state", {
  state <- .cross_state_new(character(), c("X1", "X2"), 3L)
  scored <- .cross_absorb_fixture(0L, 1:2, seed = 1610)
  expect_identical(.cross_state_absorb_slots(state, 1:2, c("X1", "X2"), scored), state)
})

test_that("integer ID ranks preserve character top-k ordering", {
  scores <- matrix(c(1, 1, 0, 1, 1, 0), 2L, 3L, byrow = TRUE)
  ids <- matrix(c("Z", "A", "A", "Z", "A", "A"), 2L, 3L, byrow = TRUE)
  levels <- sort(unique(as.vector(ids)), method = "radix")
  ranks <- matrix(match(ids, levels), nrow(ids), ncol(ids), dimnames = dimnames(ids))
  expected <- .topk_indices_cpp(scores, ids, 3L)
  observed <- .topk_indices_cpp(scores, ranks, 3L)
  expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE))
  expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )

  shared_ids <- ids[1L, ]
  shared_ranks <- match(shared_ids, levels)
  expect_identical(
    .topk_indices_cpp(scores[1L, , drop = FALSE], shared_ranks, 2L),
    .topk_indices_cpp(scores[1L, , drop = FALSE], shared_ids, 2L)
  )
  expect_error(
    .topk_indices_cpp(scores, matrix(1L, 1L, 3L), 2L),
    "same dimensions as score",
    fixed = TRUE
  )
})

test_that("missing block IDs are excluded while preserving valid candidates", {
  x_ids <- c("X1", "X2", "X3", "X4")
  index <- c(2L, 3L, 1L)
  block_ids <- c("X2", NA_character_, "X1")
  state <- .cross_state_new(paste0("T", seq_len(9L)), x_ids, 3L)
  scored <- .cross_absorb_fixture(9L, index, seed = 1612)
  expected <- .legacy_cross_state_slots(state, index, block_ids, scored)
  actual <- .cross_state_absorb_slots(state, index, block_ids, scored)
  expect_true(identical(actual, expected, num.eq = FALSE, single.NA = FALSE))
  expect_identical(
    serialize(actual, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )
})

test_that("native finite row max matches the scalar missing and signed-zero rules", {
  values <- matrix(c(
    NA, NaN, Inf, -Inf, -0, 0,
    -0, 0, 1, -Inf, NA, Inf,
    0, -0, -Inf, -Inf, NA, NaN,
    0, -0, NA, NaN, Inf, -Inf
  ), 4L, 6L, byrow = TRUE)
  finite <- values
  finite[!is.finite(finite)] <- -Inf
  expected <- finite[cbind(seq_len(nrow(finite)), max.col(finite, ties.method = "first"))]
  observed <- .Call("finite_row_max_cpp", values, PACKAGE = test_pkg_name())
  expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE))
  expect_identical(
    serialize(observed, NULL, version = 2L),
    serialize(expected, NULL, version = 2L)
  )

  values[, ] <- NA_real_
  values[2L, ] <- NaN
  values[3L, ] <- Inf
  values[4L, ] <- -Inf
  expect_identical(
    .Call("finite_row_max_cpp", values, PACKAGE = test_pkg_name()),
    rep(-Inf, nrow(values))
  )
})

test_that("native slot absorption keeps the full-block working set bounded", {
  n_test <- 2000L
  index <- seq_len(50L)
  x_ids <- paste0("X", seq_len(100L))
  state <- .cross_state_new(paste0("T", seq_len(n_test)), x_ids, 5L)
  scored <- .cross_absorb_fixture(n_test, index, seed = 1613, conflict = FALSE)
  captured <- new.env(parent = emptyenv())
  observe <- function(score, family_id, k) {
    captured$cells <- gc()
    stop(structure(
      list(message = "Captured native top-k entry", call = NULL),
      class = c("cross_absorb_memory_capture", "error", "condition")
    ))
  }
  testthat::local_mocked_bindings(
    .topk_indices_cpp = observe,
    .package = test_pkg_name()
  )
  before <- gc()
  tryCatch(
    .cross_state_absorb_slots_cpp(state, index, x_ids[index], scored),
    cross_absorb_memory_capture = function(e) invisible(NULL)
  )
  stopifnot(!is.null(captured$cells))
  after <- captured$cells
  live_bytes <-
    (after["Ncells", "used"] - before["Ncells", "used"]) * 56 +
    (after["Vcells", "used"] - before["Vcells", "used"]) * 8
  slots <- state$top_k
  bound <- 16 * n_test * (slots + length(index)) +
    16 * n_test * slots + 1024^2
  expect_lte(live_bytes, bound)
})
