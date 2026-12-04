testthat::skip_on_cran()
# test-cross-block-chunking.R — candidate-column chunking for the X scan
# (design 4.6.4.4, path b1: blocks are contiguous candidate columns and the
# full `N_t x C` matrices are still assembled). The whole-column call
# (`cross_block_bytes = Inf`) is the fixed reference every block size is
# compared against, value for value.

.chunk_child <- function(sire, dam) {
  stats::rbinom(length(sire), 1L, sire / 2) +
    stats::rbinom(length(dam), 1L, dam / 2)
}

# F1 and F2 are registered 2P+1O families. T_X1, T_X2 and T_X3 are children of
# three different unregistered pairs, so three X candidates win in the same
# run. DX2 carries exactly the DX genotype row, which makes SXxDX and SXxDX2
# tie exactly and keeps the first-column rule observable. The first ten
# markers are homozygous 0 in every parent, so T_IMPOSSIBLE has zero
# probability under `error_rate = 0` (a legitimate `-Inf` row) beside the all
# `NA` row of T_MISS.
.chunk_scenario <- function(seed = 20261019L, n_markers = 400L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  sire_ids <- c("S1", "S2", "SX", "SY", "SZ")
  dam_ids <- c("D1", "D2", "DX", "DY", "DZ", "DX2")
  parent_ids <- c(sire_ids, dam_ids)
  parent_geno <- matrix(
    stats::rbinom(length(parent_ids) * n_markers, 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  parent_geno["DX2", ] <- parent_geno["DX", ]
  parent_geno[, seq_len(10L)] <- 0
  test_geno <- rbind(
    T_X1 = .chunk_child(parent_geno["SX", ], parent_geno["DX", ]),
    T_X2 = .chunk_child(parent_geno["SY", ], parent_geno["DY", ]),
    T_X3 = .chunk_child(parent_geno["SZ", ], parent_geno["DZ", ]),
    T_F1 = .chunk_child(parent_geno["S1", ], parent_geno["D1", ]),
    T_IMPOSSIBLE = rep(1, n_markers),
    T_MISS = rep(NA_real_, n_markers)
  )
  ref_sib_geno <- rbind(
    A1 = .chunk_child(parent_geno["S1", ], parent_geno["D1", ]),
    A2 = .chunk_child(parent_geno["S2", ], parent_geno["D2", ])
  )
  genotype <- rbind(parent_geno, test_geno, ref_sib_geno)
  storage.mode(genotype) <- "numeric"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F1", "F2"),
      sire_id = c("S1", "S2"),
      dam_id = c("D1", "D2"),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = c("A1", "A2"),
      family_id = c("F1", "F2"),
      stringsAsFactors = FALSE
    ),
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    test_ids = c("T_X1", "T_X2", "T_X3", "T_F1", "T_IMPOSSIBLE", "T_MISS"),
    population_af = rep(0.5, n_markers)
  )
}

# The production candidate builder, so the row order and the `VIRTUAL:` IDs
# are the same objects the full run reads.
.chunk_candidates <- function(scenario) {
  parent_entries <- lapply(seq_len(nrow(scenario$parents)), function(index) {
    list(
      sire_id = scenario$parents$sire_id[[index]],
      dam_id = scenario$parents$dam_id[[index]]
    )
  })
  # The production pool orders parent records by ID before the cross product,
  # so sorting here reproduces the same candidate row order.
  .reg_cross_candidates(
    data.frame(parent_id = sort(scenario$sire_ids), stringsAsFactors = FALSE),
    data.frame(parent_id = sort(scenario$dam_ids), stringsAsFactors = FALSE),
    parent_entries
  )
}

.chunk_catalog <- function(scenario) {
  role_table <- data.frame(
    sample_id = c(scenario$sire_ids, scenario$dam_ids),
    role = rep(
      c("SIRE", "DAM"),
      c(length(scenario$sire_ids), length(scenario$dam_ids))
    ),
    stringsAsFactors = FALSE
  )
  .build_candidate_parents(
    role_table = role_table,
    genotype = scenario$genotype
  )
}

# Budget that yields exactly `columns` columns under the documented formula.
# The fixed term depends on the scoring route, so the caller names it.
.chunk_budget <- function(columns, n_test, n_marker, backend = "R") {
  fixed <- .cross_block_fixed_bytes(n_test, n_marker, backend)
  per_column <- .cross_block_column_bytes(n_test, n_marker)
  ceiling(fixed + (columns * per_column + 0.5) / 0.75)
}

.chunk_scored <- function(scenario, candidates, budget, backend = "R",
                          error_rate = rep(0, ncol(scenario$genotype))) {
  .score_registered_crosses(
    genotype = scenario$genotype,
    candidates = candidates,
    test_ids = scenario$test_ids,
    error_rate = error_rate,
    population_af = scenario$population_af,
    backend = backend,
    cross_block_bytes = budget
  )
}

# The strict comparator of design 4.6.4.2: signed zero and missing values are
# distinguished, not just the largest finite difference.
.chunk_same <- function(left, right) {
  identical(left, right, num.eq = FALSE, single.NA = FALSE)
}

.chunk_assign <- function(scenario, budget, backend = "R") {
  candidates <- .chunk_catalog(scenario)
  withr::with_options(list(sibswift.cross_block_bytes = budget), {
    suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                       ref_sibs, test_ids = scenario$test_ids, candidate_parents = candidates,
                     population_af = scenario$population_af, family_prior = c(F1 = 0.45, F2 = 0.45),
                     unknown_prior = 0.1, backend = backend, control = list(min_effective_markers = 50L,
                       store_full_matrices = TRUE)))
  })
}

# A valid block as `.score_registered_crosses()` receives it, for fault
# injection into the layout/type checks.
.chunk_block_parts <- function(scenario, candidates, backend = "R") {
  whole <- .chunk_scored(scenario, candidates, Inf, backend = backend)
  list(
    test_ids = scenario$test_ids,
    family_ids = as.character(candidates$proposed_family_id),
    scored = list(
      loglik = whole$loglik,
      log_bf = whole$log_bf,
      effective = whole$effective,
      relationship_effective = whole$relationship_effective,
      paternal_half_sib_loglik = whole$paternal_half_sib_loglik,
      maternal_half_sib_loglik = whole$maternal_half_sib_loglik
    ),
    conflict = whole$conflict,
    conflict_effective = whole$conflict_effective
  )
}

# Cross-backend rule of design 4.6.4.2: integer matrices, names, order,
# missing positions and special values agree exactly; finite scores agree to
# 1e-10. `is.finite()` is FALSE for NA, NaN, Inf and -Inf, and the values at
# those positions are compared with `identical()`, so the four kinds stay
# distinct.
.chunk_backend_same <- function(left, right) {
  if (!identical(typeof(left), typeof(right))) {
    return(FALSE)
  }
  if (!identical(dim(left), dim(right))) {
    return(FALSE)
  }
  if (!identical(dimnames(left), dimnames(right))) {
    return(FALSE)
  }
  if (is.integer(left) || is.integer(right)) {
    return(identical(left, right))
  }
  special_left <- !is.finite(left)
  special_right <- !is.finite(right)
  if (!identical(special_left, special_right)) {
    return(FALSE)
  }
  if (!identical(left[special_left], right[special_right])) {
    return(FALSE)
  }
  finite <- is.finite(left)
  all(abs(left[finite] - right[finite]) <= 1e-10)
}

test_that("the equivalence comparator separates signed zero and missing values", {
  expect_true(.chunk_same(0, 0))
  expect_false(.chunk_same(0, -0))
  expect_false(.chunk_same(NA_real_, NaN))
  expect_false(.chunk_same(Inf, -Inf))
  expect_false(.chunk_same(c(1, NA), c(1, NaN)))
  expect_false(.chunk_same(c(-Inf, 1), c(Inf, 1)))
})

test_that("the block budget takes the largest whole column count", {
  n_test <- 6L
  n_marker <- 400L
  n_candidates <- 1000L
  for (backend in c("cpp", "R")) {
    per_column <- .cross_block_column_bytes(n_test, n_marker)
    fixed <- .cross_block_fixed_bytes(n_test, n_marker, backend)
    for (budget in c(160 * 1024^2, 256 * 1024^2, 512 * 1024^2)) {
      plan <- .cross_block_columns(
        n_candidates = n_candidates,
        n_test = n_test,
        n_marker = n_marker,
        cross_block_bytes = budget,
        backend = backend
      )
      expected <- floor((budget - fixed) * 0.75 / per_column)
      expect_identical(
        plan$block_columns, as.integer(min(expected, n_candidates)),
        info = paste("backend", backend, "budget", budget)
      )
      expect_identical(plan$block_bytes, as.numeric(budget))
      # One more column would put the block past the budget, margin included.
      expect_gt(fixed + (expected + 1) * per_column / 0.75, budget)
    }
  }
  unbounded <- .cross_block_columns(
    n_candidates = n_candidates,
    n_test = n_test,
    n_marker = n_marker,
    cross_block_bytes = Inf,
    backend = "cpp"
  )
  expect_identical(unbounded$block_columns, n_candidates)
  expect_identical(unbounded$block_bytes, Inf)
})

test_that("the fixed term carries N_test x N_marker and the route", {
  n_test <- 1000L
  n_marker <- 5000L
  fixed_cpp <- .cross_block_fixed_bytes(n_test, n_marker, "cpp")
  fixed_r <- .cross_block_fixed_bytes(n_test, n_marker, "R")
  # The compiled route copies the test matrix (8 bytes per cell) and encodes
  # it once (1 byte per cell).
  expect_gte(fixed_cpp, 9 * n_test * n_marker)
  # The pure-R route also keeps three per-individual vectors.
  expect_gt(fixed_r, fixed_cpp)
  expect_gte(fixed_r - fixed_cpp, 19 * n_test * n_marker)
  # Doubling the test count grows the fixed term; it is not a constant.
  expect_gt(
    .cross_block_fixed_bytes(2L * n_test, n_marker, "cpp"),
    fixed_cpp
  )
  # Per column, the previous block's six returned matrices are still bound
  # while the next kernel call allocates its own outputs.
  expect_identical(
    .cross_block_column_bytes(100L, 0L),
    as.numeric(104 * 100L + 1024)
  )
})

test_that("a single column that does not fit is refused before allocation", {
  # The review's boundary: N_test = N_marker = 10000 needs about 9e8 bytes on
  # the compiled route before any candidate column is added, so the 512 MiB
  # default cannot hold even one column.
  for (backend in c("cpp", "R")) {
    expect_error(
      .cross_block_columns(
        n_candidates = 1L,
        n_test = 10000L,
        n_marker = 10000L,
        cross_block_bytes = 512 * 1024^2,
        backend = backend
      ),
      "cannot hold one candidate column"
    )
  }
  # A budget just above fixed + one column yields exactly one column, and a
  # budget just below it is refused rather than widened.
  n_test <- 6L
  n_marker <- 400L
  fixed <- .cross_block_fixed_bytes(n_test, n_marker, "cpp")
  per_column <- .cross_block_column_bytes(n_test, n_marker)
  one_column <- .chunk_budget(1L, n_test, n_marker, backend = "cpp")
  plan <- .cross_block_columns(
    n_candidates = 10L,
    n_test = n_test,
    n_marker = n_marker,
    cross_block_bytes = one_column,
    backend = "cpp"
  )
  expect_identical(plan$block_columns, 1L)
  expect_error(
    .cross_block_columns(
      n_candidates = 10L,
      n_test = n_test,
      n_marker = n_marker,
      cross_block_bytes = fixed + 0.5 * per_column / 0.75,
      backend = "cpp"
    ),
    "cannot hold one candidate column"
  )
})

test_that("an impossible budget is refused and never widened past it", {
  expect_error(
    .cross_block_columns(
      n_candidates = 10L,
      n_test = 6L,
      n_marker = 400L,
      cross_block_bytes = 16 * 1024^2,
      backend = "R"
    ),
    "cannot hold one candidate column"
  )
  expect_error(.cross_block_budget(0), "positive number")
  expect_error(.cross_block_budget(-1024), "positive number")
  expect_error(.cross_block_budget(NA_real_), "positive number")
  expect_error(.cross_block_budget("512"), "positive number")
  expect_error(.cross_block_budget(c(512, 1024)), "positive number")
})

test_that("blocked scoring matches the whole-column call bit for bit in R", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario()
  candidates <- .chunk_candidates(scenario)
  fields <- c(
    "loglik", "log_bf", "effective", "relationship_effective",
    "paternal_half_sib_loglik", "maternal_half_sib_loglik",
    "conflict", "conflict_effective", "backend_used"
  )
  whole <- .chunk_scored(scenario, candidates, Inf, backend = "R")
  expect_identical(nrow(whole$blocks), 1L)
  for (columns in c(1L, 2L, 3L, 40L)) {
    budget <- .chunk_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      backend = "R"
    )
    blocked <- .chunk_scored(scenario, candidates, budget, backend = "R")
    for (field in fields) {
      expect_true(
        .chunk_same(whole[[field]], blocked[[field]]),
        info = paste("field", field, "columns", columns)
      )
    }
    expect_identical(blocked$cross_block_bytes, as.numeric(budget))
    expect_identical(
      nrow(blocked$blocks),
      as.integer(ceiling(nrow(candidates) / columns))
    )
  }
  # The fixture really carries the two extreme rows the comparison relies on.
  expect_true(all(is.infinite(whole$loglik["T_IMPOSSIBLE", ])))
  expect_true(all(whole$loglik["T_IMPOSSIBLE", ] < 0))
  expect_true(all(is.na(whole$loglik["T_MISS", ])))
})

test_that("blocked scoring matches the whole-column call bit for bit in C++", {
  skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "compiled cross kernel not loaded"
  )
  scenario <- .chunk_scenario()
  candidates <- .chunk_candidates(scenario)
  fields <- c(
    "loglik", "log_bf", "effective", "relationship_effective",
    "paternal_half_sib_loglik", "maternal_half_sib_loglik",
    "conflict", "conflict_effective", "backend_used"
  )
  whole <- .chunk_scored(scenario, candidates, Inf, backend = "cpp")
  for (columns in c(1L, 2L, 3L, 40L)) {
    budget <- .chunk_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      backend = "cpp"
    )
    blocked <- .chunk_scored(scenario, candidates, budget, backend = "cpp")
    for (field in fields) {
      expect_true(
        .chunk_same(whole[[field]], blocked[[field]]),
        info = paste("field", field, "columns", columns)
      )
    }
  }
})

test_that("the compiled backend matches the pure-R oracle under blocking", {
  skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "compiled cross kernel not loaded"
  )
  scenario <- .chunk_scenario()
  candidates <- .chunk_candidates(scenario)
  # Different block widths on purpose: the comparison also covers a block
  # boundary that falls in a different place on each route.
  # `backend = "R"` selects the family model; `.score_tests()` reads
  # `sibswift.score_backend` on its own, so each side pins the kernel it means.
  reference <- withr::with_options(
    list(sibswift.score_backend = "R"),
    .chunk_scored(
      scenario, candidates,
      .chunk_budget(
        3L, length(scenario$test_ids), ncol(scenario$genotype), backend = "R"
      ),
      backend = "R"
    )
  )
  compiled <- withr::with_options(
    list(sibswift.score_backend = "cpp"),
    .chunk_scored(
      scenario, candidates,
      .chunk_budget(
        2L, length(scenario$test_ids), ncol(scenario$genotype), backend = "cpp"
      ),
      backend = "cpp"
    )
  )
  expect_identical(nrow(reference$blocks), 10L)
  expect_identical(nrow(compiled$blocks), 14L)

  # Package convention: integer counts, names, order and special values must
  # agree exactly; finite scores agree to 1e-10. All eight matrices are
  # checked, not only the two likelihood columns.
  fields <- c(
    "loglik", "log_bf", "paternal_half_sib_loglik",
    "maternal_half_sib_loglik", "effective", "relationship_effective",
    "conflict", "conflict_effective"
  )
  for (field in fields) {
    expect_true(
      .chunk_backend_same(reference[[field]], compiled[[field]]),
      info = field
    )
  }
  expect_identical(
    attr(reference$conflict, "effective_marker_count"),
    attr(compiled$conflict, "effective_marker_count")
  )
  # The fixture carries both special kinds, so the comparison is not vacuous.
  expect_true(any(is.na(reference$loglik["T_MISS", ])))
  expect_true(all(is.infinite(reference$loglik["T_IMPOSSIBLE", ])))
  expect_true(all(reference$loglik["T_IMPOSSIBLE", ] < 0))
  expect_true(any(!is.finite(reference$loglik)))
})

test_that("special values keep their identity across a block boundary", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario()
  candidates <- .chunk_candidates(scenario)
  candidate_ids <- as.character(candidates$proposed_family_id)
  test_ids <- scenario$test_ids
  # Built at run time: a `-0` literal inside the mocked core can be folded to
  # `+0` once the function is byte-compiled, which would erase the very sign
  # this test is about.
  infinite <- Inf
  negative_zero <- -1 / infinite

  # A controlled core return: one row mixes NA, NaN, -Inf, +Inf, -0 and +0
  # down the candidate axis, and a second row is entirely missing in the
  # first block while carrying finite values in every later block. The
  # assembled matrices must reproduce both without the block loop writing
  # over a missing cell or turning one special kind into another.
  continuous <- function(n_test, family_ids, global) {
    value <- matrix(
      0,
      nrow = n_test, ncol = length(family_ids),
      dimnames = list(test_ids, family_ids)
    )
    for (j in seq_along(family_ids)) {
      g <- global[[j]]
      value[1L, j] <- if (g == 1L) {
        NA_real_
      } else if (g == 2L) {
        NaN
      } else if (g == 3L) {
        -Inf
      } else if (g == 4L) {
        Inf
      } else if (g == 5L) {
        negative_zero
      } else if (g == 6L) {
        0
      } else {
        g + 0.25
      }
      value[2L, j] <- if (g <= 2L) NA_real_ else g + 0.5
    }
    value
  }
  counts <- function(n_test, family_ids, global) {
    value <- matrix(
      0L,
      nrow = n_test, ncol = length(family_ids),
      dimnames = list(test_ids, family_ids)
    )
    for (j in seq_along(family_ids)) {
      g <- global[[j]]
      value[1L, j] <- if (g == 1L) NA_integer_ else as.integer(g)
      value[2L, j] <- if (g <= 2L) NA_integer_ else as.integer(2L * g)
    }
    value
  }
  mock_scores <- function(...) {
    call <- list(...)
    family_ids <- names(call$parents)
    global <- match(family_ids, candidate_ids)
    list(
      loglik = continuous(length(call$test_ids), family_ids, global),
      log_bf = continuous(length(call$test_ids), family_ids, global),
      paternal_half_sib_loglik = continuous(
        length(call$test_ids), family_ids, global
      ),
      maternal_half_sib_loglik = continuous(
        length(call$test_ids), family_ids, global
      ),
      effective = counts(length(call$test_ids), family_ids, global),
      relationship_effective = counts(length(call$test_ids), family_ids, global)
    )
  }
  mock_conflict <- function(...) {
    call <- list(...)
    family_ids <- names(call$parents)
    global <- match(family_ids, candidate_ids)
    out <- continuous(length(call$test_ids), family_ids, global)
    attr(out, "effective_marker_count") <-
      counts(length(call$test_ids), family_ids, global)
    out
  }
  local_mocked_bindings(
    .cross_scores_r = mock_scores,
    .conflict_prepared = mock_conflict,
    .package = test_pkg_name()
  )

  whole <- .chunk_scored(scenario, candidates, Inf, backend = "R")
  blocked <- .chunk_scored(
    scenario, candidates,
    .chunk_budget(
      2L, length(test_ids), ncol(scenario$genotype), backend = "R"
    ),
    backend = "R"
  )
  expect_identical(nrow(blocked$blocks), 14L)
  for (field in c(
    "loglik", "log_bf", "paternal_half_sib_loglik",
    "maternal_half_sib_loglik", "effective", "relationship_effective",
    "conflict", "conflict_effective"
  )) {
    expect_true(.chunk_same(whole[[field]], blocked[[field]]), info = field)
  }

  # The same cell keeps each special kind exactly.
  expect_true(is.na(whole$loglik["T_X1", 1L]))
  expect_false(is.nan(whole$loglik["T_X1", 1L]))
  expect_true(is.nan(whole$loglik["T_X1", 2L]))
  expect_true(is.infinite(whole$loglik["T_X1", 3L]))
  expect_true(whole$loglik["T_X1", 3L] < 0)
  expect_true(is.infinite(whole$loglik["T_X1", 4L]))
  expect_true(whole$loglik["T_X1", 4L] > 0)
  expect_true(.chunk_same(unname(whole$loglik["T_X1", 5L]), negative_zero))
  expect_true(1 / unname(whole$loglik["T_X1", 5L]) < 0)
  expect_true(.chunk_same(unname(whole$loglik["T_X1", 6L]), 0))
  expect_false(.chunk_same(
    unname(whole$loglik["T_X1", 5L]),
    unname(whole$loglik["T_X1", 6L])
  ))

  # The second row is all missing in block 1 and finite from block 2 on; the
  # fill must not overwrite that boundary with the template's zeros.
  expect_true(all(is.na(whole$loglik["T_X2", 1:2])))
  expect_true(all(is.finite(whole$loglik["T_X2", 3:28])))
  expect_true(is.na(whole$effective["T_X1", 1L]))
  expect_identical(unname(whole$effective["T_X1", 3L]), 3L)
  expect_true(all(is.na(whole$effective["T_X2", 1:2])))
  expect_identical(
    unname(whole$effective["T_X2", 3:4]),
    c(6L, 8L)
  )
})

test_that("exact ties keep the earliest column under every block size", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario()
  candidates <- .chunk_candidates(scenario)
  tied <- c("VIRTUAL:SXxDX", "VIRTUAL:SXxDX2")
  expect_true(all(tied %in% candidates$proposed_family_id))
  whole <- .chunk_scored(scenario, candidates, Inf)
  expect_true(.chunk_same(
    unname(whole$loglik["T_X1", tied[[1L]]]),
    unname(whole$loglik["T_X1", tied[[2L]]])
  ))
  expect_identical(
    colnames(whole$loglik)[which.max(whole$loglik["T_X1", ])],
    tied[[1L]]
  )
  reference_row <- whole$loglik["T_X1", ]
  for (columns in c(1L, 2L, 3L)) {
    budget <- .chunk_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      backend = "R"
    )
    blocked <- .chunk_scored(scenario, candidates, budget)
    expect_true(.chunk_same(reference_row, blocked$loglik["T_X1", ]))
    expect_identical(
      colnames(blocked$loglik)[which.max(blocked$loglik["T_X1", ])],
      tied[[1L]]
    )
  }
})

test_that("near ties below 1e-10 stay ordered and identical under blocking", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(seed = 7L, n_markers = 200L)
  candidates <- .chunk_candidates(scenario)
  # An error rate just under 2/3 makes the emission almost uniform, so the
  # top two candidates differ by a few 1e-11: a near tie the comparison must
  # resolve by exact value rather than by a tolerance.
  near_rate <- rep(2 / 3 - 1e-6, ncol(scenario$genotype))
  whole <- .chunk_scored(
    scenario, candidates, Inf, backend = "R", error_rate = near_rate
  )
  gap <- function(values) {
    ordered <- sort(values, decreasing = TRUE)
    ordered[[1L]] - ordered[[2L]]
  }
  for (test_id in c("T_X2", "T_X3")) {
    expect_gt(gap(whole$loglik[test_id, ]), 0)
    expect_lt(gap(whole$loglik[test_id, ]), 1e-10)
  }
  top <- function(result, test_id) {
    colnames(result$loglik)[which.max(result$loglik[test_id, ])]
  }
  expect_identical(top(whole, "T_X2"), "VIRTUAL:SYxDY")
  expect_identical(top(whole, "T_X3"), "VIRTUAL:SZxDZ")
  for (columns in c(1L, 2L, 3L)) {
    budget <- .chunk_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      backend = "R"
    )
    blocked <- .chunk_scored(
      scenario, candidates, budget, backend = "R", error_rate = near_rate
    )
    for (test_id in c("T_X2", "T_X3")) {
      expect_true(.chunk_same(
        whole$loglik[test_id, ], blocked$loglik[test_id, ]
      ))
      expect_identical(top(blocked, test_id), top(whole, test_id))
    }
  }
})

test_that("the block record names every candidate once in candidate order", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 120L)
  candidates <- .chunk_candidates(scenario)
  budget <- .chunk_budget(
    3L, length(scenario$test_ids), ncol(scenario$genotype), backend = "R"
  )
  blocked <- .chunk_scored(scenario, candidates, budget)
  blocks <- blocked$blocks
  expect_identical(names(blocks), c(
    "block", "first_column", "last_column", "n_columns",
    "first_family_id", "last_family_id", "column_order"
  ))
  expect_identical(blocks$block, seq_len(nrow(blocks)))
  expect_identical(blocks$first_column[[1L]], 1L)
  expect_identical(blocks$last_column[[nrow(blocks)]], nrow(candidates))
  expect_identical(
    blocks$last_column[-nrow(blocks)] + 1L, blocks$first_column[-1L]
  )
  expect_identical(sum(blocks$n_columns), nrow(candidates))
  expect_identical(
    blocks$n_columns, blocks$last_column - blocks$first_column + 1L
  )
  expect_identical(
    blocks$first_family_id,
    candidates$proposed_family_id[blocks$first_column]
  )
  expect_identical(
    blocks$last_family_id,
    candidates$proposed_family_id[blocks$last_column]
  )
  expect_identical(blocks$column_order, rep("candidate_order", nrow(blocks)))
  expect_identical(blocked$cross_block_bytes, as.numeric(budget))
})

test_that("an empty candidate set keeps its zero-column shape", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 100L)
  candidates <- .chunk_candidates(scenario)
  empty_candidates <- candidates[0L, , drop = FALSE]
  budget <- 32 * 1024^2
  empty <- .chunk_scored(scenario, empty_candidates, budget)
  for (field in c(
    "loglik", "log_bf", "effective", "relationship_effective",
    "paternal_half_sib_loglik", "maternal_half_sib_loglik",
    "conflict", "conflict_effective"
  )) {
    expect_identical(
      dim(empty[[field]]),
      c(length(scenario$test_ids), 0L)
    )
    expect_identical(rownames(empty[[field]]), scenario$test_ids)
    # R drops a zero-length dimension name list, so the zero-column shape
    # carries no column names rather than an empty character vector.
    expect_null(colnames(empty[[field]]))
  }
  expect_identical(nrow(empty$blocks), 0L)
  expect_identical(empty$cross_block_bytes, as.numeric(budget))
  # No column is ever allocated, so a budget below one column is harmless.
  tiny <- .chunk_scored(scenario, empty_candidates, 16 * 1024^2)
  expect_identical(nrow(tiny$blocks), 0L)
})

test_that("block validation checks the requested axis and the frozen type", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario()
  parts <- .chunk_block_parts(scenario, .chunk_candidates(scenario))
  check <- function(value) {
    .assert_cross_block(
      block = 2L,
      test_ids = value$test_ids,
      family_ids = value$family_ids,
      scored = value$scored,
      conflict = value$conflict,
      conflict_effective = value$conflict_effective
    )
  }
  expect_true(check(parts))

  reverse_rows <- function(value) {
    value[rev(seq_len(nrow(value))), , drop = FALSE]
  }
  reverse_columns <- function(value) {
    value[, rev(seq_len(ncol(value))), drop = FALSE]
  }
  blank_rows <- function(value) {
    rownames(value) <- NULL
    value
  }
  as_double <- function(value) {
    matrix(
      as.numeric(value),
      nrow = nrow(value), ncol = ncol(value),
      dimnames = dimnames(value)
    )
  }
  as_zero_integer <- function(value) {
    matrix(
      0L,
      nrow = nrow(value), ncol = ncol(value),
      dimnames = dimnames(value)
    )
  }
  replace <- function(value, field, replacement) {
    if (field %in% names(value$scored)) {
      value$scored[[field]] <- replacement
    } else {
      value[[field]] <- replacement
    }
    value
  }
  original <- function(parts, field) {
    if (field %in% names(parts$scored)) {
      parts$scored[[field]]
    } else {
      parts[[field]]
    }
  }

  fields <- c(
    names(parts$scored), "conflict", "conflict_effective"
  )
  count_fields <- c(
    "effective", "relationship_effective", "conflict_effective"
  )
  score_fields <- setdiff(fields, count_fields)

  # Every matrix is checked against the requested test axis, not against
  # another returned matrix. A synchronized row swap keeps the returned
  # matrices consistent with each other, so only this comparison catches it.
  swapped <- parts
  swapped$scored <- lapply(parts$scored, reverse_rows)
  swapped$conflict <- reverse_rows(parts$conflict)
  swapped$conflict_effective <- reverse_rows(parts$conflict_effective)
  expect_error(check(swapped), "row names")
  for (field in fields) {
    value <- original(parts, field)
    expect_error(
      check(replace(parts, field, reverse_rows(value))),
      "row names",
      info = field
    )
    expect_error(
      check(replace(parts, field, blank_rows(value))),
      "row names",
      info = field
    )
    expect_error(
      check(replace(parts, field, reverse_columns(value))),
      "column names",
      info = field
    )
  }

  # A block that returns fewer columns than requested must not leave a hole.
  expect_error(
    check(replace(
      parts, "loglik",
      parts$scored$loglik[, -1L, drop = FALSE]
    )),
    "expected"
  )

  # Five matrices carry continuous values and three carry integer counts; the
  # implicit promotion done while filling must never stand in for this check.
  for (field in count_fields) {
    value <- original(parts, field)
    fractional <- as_double(value)
    fractional[] <- 1.5
    expect_error(
      check(replace(parts, field, as_double(value))),
      "type",
      info = field
    )
    expect_error(
      check(replace(parts, field, fractional)),
      "type",
      info = field
    )
  }
  for (field in score_fields) {
    expect_error(
      check(replace(parts, field, as_zero_integer(original(parts, field)))),
      "type",
      info = field
    )
  }
})

test_that("a synchronised row swap is refused before any block is written", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 120L)
  candidates <- .chunk_candidates(scenario)
  original_scores <- get(".cross_scores_r", envir = asNamespace(test_pkg_name()))
  original_conflict <- get(
    ".conflict_prepared",
    envir = asNamespace(test_pkg_name())
  )
  local_mocked_bindings(
    .cross_scores_r = function(...) {
      out <- do.call(original_scores, list(...))
      lapply(out, function(value) {
        value[rev(seq_len(nrow(value))), , drop = FALSE]
      })
    },
    .conflict_prepared = function(...) {
      out <- do.call(original_conflict, list(...))
      count <- out[rev(seq_len(nrow(out))), , drop = FALSE]
      attr(count, "effective_marker_count") <-
        attr(out, "effective_marker_count")[
          rev(seq_len(nrow(out))), , drop = FALSE
        ]
      count
    },
    .package = test_pkg_name()
  )
  expect_error(
    .chunk_scored(
      scenario, candidates,
      .chunk_budget(
        2L, length(scenario$test_ids), ncol(scenario$genotype), backend = "R"
      ),
      backend = "R"
    ),
    "row names"
  )
})

test_that("a fractional count is refused instead of being published", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 120L)
  candidates <- .chunk_candidates(scenario)
  original <- get(".cross_scores_r", envir = asNamespace(test_pkg_name()))
  local_mocked_bindings(
    .cross_scores_r = function(...) {
      out <- do.call(original, list(...))
      out$effective <- matrix(
        1.5,
        nrow = nrow(out$effective), ncol = ncol(out$effective),
        dimnames = dimnames(out$effective)
      )
      out
    },
    .package = test_pkg_name()
  )
  expect_error(
    .chunk_scored(
      scenario, candidates,
      .chunk_budget(
        2L, length(scenario$test_ids), ncol(scenario$genotype), backend = "R"
      ),
      backend = "R"
    ),
    "type"
  )
})

test_that("a failing block returns no partial result from assign_families", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 120L)
  candidates <- .chunk_catalog(scenario)
  original <- get(".cross_scores_r", envir = asNamespace(test_pkg_name()))
  local_mocked_bindings(
    .cross_scores_r = function(genotype, parents, test_ids,
                                    error_rate, population_af) {
      out <- original(
        genotype = genotype,
        parents = parents,
        test_ids = test_ids,
        error_rate = error_rate,
        population_af = population_af
      )
      out$loglik <- out$loglik[, -1L, drop = FALSE]
      out
    },
    .package = test_pkg_name()
  )
  withr::local_options(
    sibswift.cross_block_bytes = .chunk_budget(
      2L, length(scenario$test_ids), ncol(scenario$genotype), backend = "R"
    )
  )
  expect_error(
    suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                       ref_sibs, test_ids = scenario$test_ids, candidate_parents = candidates,
                     population_af = scenario$population_af, backend = "R", control = list(
                       min_effective_markers = 50L, store_full_matrices = TRUE))),
    "did not return the expected matrix layout"
  )
})

test_that("assign_families is bit-identical across block sizes with full matrices", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario()
  whole <- .chunk_assign(scenario, Inf)
  winners <- stats::setNames(
    whole$assignment$top1_family, whole$assignment$individual_id
  )[c("T_X1", "T_X2", "T_X3")]
  # More than two X candidates win in the same run, each for its own test.
  expect_identical(
    unname(winners),
    c("VIRTUAL:SXxDX", "VIRTUAL:SYxDY", "VIRTUAL:SZxDZ")
  )
  expect_identical(whole$params$n_mating_candidates_examined, 28L)
  expect_identical(nrow(whole$params$cross_blocks), 1L)
  expect_identical(whole$params$cross_block_bytes, Inf)
  x_rows <- whole$assignment$individual_id %in% c("T_X1", "T_X2", "T_X3")
  expect_true(all(is.finite(whole$assignment$top1_posterior[x_rows])))
  expect_true(all(is.finite(whole$assignment$unknown_posterior[x_rows])))
  # The all-NA test keeps its missing posterior; the comparison below still
  # requires it to be the same value under every block size.
  expect_true(is.na(
    whole$assignment$top1_posterior[whole$assignment$individual_id == "T_MISS"]
  ))

  fields <- setdiff(names(whole), "params")
  params <- setdiff(
    names(whole$params),
    c("cross_blocks", "cross_block_bytes", "cross_scan_blocks")
  )
  candidate_ids <- .chunk_candidates(scenario)$proposed_family_id
  for (columns in c(1L, 2L, 3L, 40L)) {
    budget <- .chunk_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      backend = "R"
    )
    blocked <- .chunk_assign(scenario, budget)
    for (field in fields) {
      expect_true(
        .chunk_same(whole[[field]], blocked[[field]]),
        info = paste("field", field, "columns", columns)
      )
    }
    for (field in params) {
      left <- whole$params[[field]]
      right <- blocked$params[[field]]
      if (identical(field, "native_status")) {
        left <- strip_native_counts_status(left)
        right <- strip_native_counts_status(right)
      }
      expect_true(
        .chunk_same(left, right),
        info = paste("param", field, "columns", columns)
      )
    }
    expect_identical(blocked$params$cross_block_bytes, as.numeric(budget))
    expect_identical(
      blocked$params$cross_blocks,
      .cross_block_table(candidate_ids, min(columns, length(candidate_ids)))
    )
  }
})

test_that("compiled assign_families is exact across block sizes with priors", {
  skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "compiled cross kernel not loaded"
  )
  withr::local_options(sibswift.score_backend = "cpp")
  scenario <- .chunk_scenario()
  whole <- .chunk_assign(scenario, Inf, backend = "cpp")
  expect_identical(whole$params$n_mating_candidates_examined, 28L)
  expect_identical(nrow(whole$params$cross_blocks), 1L)
  expect_identical(whole$params$cross_block_bytes, Inf)
  x_rows <- whole$assignment$individual_id %in% c("T_X1", "T_X2", "T_X3")
  # The priors really reach the public posterior columns.
  expect_true(all(is.finite(whole$assignment$top1_posterior[x_rows])))
  expect_true(all(is.finite(whole$assignment$unknown_posterior[x_rows])))

  fields <- c(
    "assignment", "topk", "new_mating_candidates",
    "provisional_parent_pairs"
  )
  candidate_ids <- .chunk_candidates(scenario)$proposed_family_id
  for (columns in c(1L, 2L, 3L)) {
    budget <- .chunk_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      backend = "cpp"
    )
    blocked <- .chunk_assign(scenario, budget, backend = "cpp")
    for (field in fields) {
      expect_true(
        .chunk_same(whole[[field]], blocked[[field]]),
        info = paste("field", field, "columns", columns)
      )
    }
    # Exact, not the wider cross-backend tolerance: both runs use the same
    # compiled route, so every digit must match.
    expect_true(.chunk_same(
      whole$assignment$top1_posterior, blocked$assignment$top1_posterior
    ))
    expect_true(.chunk_same(
      whole$assignment$unknown_posterior, blocked$assignment$unknown_posterior
    ))
    expect_identical(
      blocked$params$cross_blocks,
      .cross_block_table(candidate_ids, min(columns, length(candidate_ids)))
    )
  }
})

test_that("assign_families refuses an impossible budget without a partial result", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 120L)
  candidates <- .chunk_catalog(scenario)
  withr::local_options(sibswift.cross_block_bytes = 16 * 1024^2)
  expect_error(
    suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                       ref_sibs, test_ids = scenario$test_ids, candidate_parents = candidates,
                     population_af = scenario$population_af, backend = "R", control = list(
                       min_effective_markers = 50L, store_full_matrices = TRUE))),
    "cannot hold one candidate column"
  )
})

test_that("the provisional scan records its blocks and stays bit-identical", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .chunk_scenario(n_markers = 200L)
  candidates <- .chunk_candidates(scenario)
  requests <- list(
    list(family_id = "F_PROV1", ref_sib_id = "T_X1"),
    list(family_id = "F_PROV2", ref_sib_id = "T_X2")
  )
  rate <- rep(0.001, ncol(scenario$genotype))
  whole <- .provisional_scan_pairs(
    genotype = scenario$genotype,
    candidates = candidates,
    scan_requests = requests,
    error_rate = rate,
    population_af = scenario$population_af,
    backend = "R",
    cross_block_bytes = Inf
  )
  expect_identical(nrow(whole$blocks), 1L)
  budget <- .chunk_budget(
    3L, length(scenario$test_ids), ncol(scenario$genotype), backend = "R"
  )
  blocked <- .provisional_scan_pairs(
    genotype = scenario$genotype,
    candidates = candidates,
    scan_requests = requests,
    error_rate = rate,
    population_af = scenario$population_af,
    backend = "R",
    cross_block_bytes = budget
  )
  expect_true(.chunk_same(whole$pairs, blocked$pairs))
  expect_identical(
    nrow(blocked$blocks),
    as.integer(ceiling(nrow(candidates) / 3L))
  )
  expect_identical(blocked$pairs[[1L]]$family_id, "F_PROV1")
  expect_identical(blocked$pairs[[2L]]$family_id, "F_PROV2")
})

test_that("UNKNOWN family posterior uses the background position in full and bounded layouts", {
  scenario <- .chunk_scenario(n_markers = 60L)
  scenario$parents$family_id[scenario$parents$family_id == "F1"] <- "UNKNOWN"
  scenario$ref_sibs$family_id[scenario$ref_sibs$family_id == "F1"] <- "UNKNOWN"
  candidates <- .chunk_catalog(scenario)
  run <- function(store) {
    budget <- if (store) {
      Inf
    } else {
      .chunk_budget(2L, length(scenario$test_ids), ncol(scenario$genotype))
    }
    withr::with_options(list(sibswift.cross_block_bytes = budget), {
      suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                         ref_sibs, test_ids = scenario$test_ids, candidate_parents = candidates,
                       population_af = scenario$population_af, family_prior = c(UNKNOWN = 0.45, F2 = 0.45),
                       unknown_prior = 0.1, backend = "R", control = list(min_effective_markers = 20L,
                         store_full_matrices = store)))
    })
  }
  full <- run(TRUE)
  bounded <- run(FALSE)

  expect_true("UNKNOWN" %in% colnames(full$score_matrix))
  # The near-best X candidates SYxDX and SYxDX2 are gated out of the full
  # decision score matrix. The bounded second pass must reapply the same
  # per-block eligibility rule; summing raw X scores here is the regression
  # this comparison guards.
  expect_equal(
    full$assignment$top1_posterior,
    bounded$assignment$top1_posterior,
    tolerance = 1e-10
  )
  expect_equal(
    full$assignment$unknown_posterior,
    bounded$assignment$unknown_posterior,
    tolerance = 1e-10
  )
  row <- full$assignment[full$assignment$individual_id == "T_F1", , drop = FALSE]
  expect_identical(row$top1_family, "UNKNOWN")
  score <- full$score_matrix["T_F1", ]
  maximum <- max(score)
  denominator <- sum(exp(score - maximum)) + exp(0 - maximum)
  expected_unknown <- exp(0 - maximum) / denominator
  expect_equal(row$unknown_posterior, expected_unknown, tolerance = 1e-12)
  expect_equal(row$top1_posterior + row$unknown_posterior +
    sum(exp(score[-match(row$top1_family, names(score))] - maximum)) / denominator,
  1,
  tolerance = 1e-12)
})
