testthat::skip_on_cran()
if (nzchar(Sys.getenv("R_COVR"))) {
  testthat::skip("Heavy stress suite; run in full under R CMD check")
}

# test-x-scan-bounded.R — bounded per-block aggregation for the X scan
# (design section 4.6.4.4, path b2). The whole-column call with
# `store_full_matrices = TRUE` and `cross_block_bytes = Inf` is the fixed
# reference. Every public decision field must match value for value; only
# `top1_posterior` and `unknown_posterior` may differ, by at most 1e-10, and
# the failure message reports the maximum absolute difference.
#
# The fixtures follow design section 4.6.4.7 A:
#   * more than two X candidates win in the same run;
#   * an exact tie and a near tie (below 1e-10) are both present;
#   * all-NA rows sit beside all-`-Inf` rows in one run;
#   * an empty candidate set, a single candidate and non-ASCII IDs run;
#   * a million-column pressure fixture puts the winner first, in the middle
#     and last;
#   * negative controls: block-local summation, a tolerance applied to the
#     exact layout, a truncated top-k, and corrupted posterior traces.

.b2_child <- function(sire, dam) {
  stats::rbinom(length(sire), 1L, sire / 2) +
    stats::rbinom(length(dam), 1L, dam / 2)
}

# F1 and F2 are registered 2P+1O families. T_X1, T_X2 and T_X3 are children of
# three different unregistered pairs, so three X candidates win in one run.
# DX2 carries exactly the DX genotype row, which makes SXxDX and SXxDX2 tie
# exactly and keeps the first-column rule observable. The first five markers
# are homozygous 0 in every parent: under `error_rate = 0` T_IMPOSSIBLE is an
# all-`-Inf` row and T_MIX is a second one (its first five child calls are
# impossible and the next five markers are missing), while T_MISS is an all-NA
# row. The three kinds therefore share one state matrix.
.b2_scenario <- function(seed = 20261020L, n_markers = 120L) {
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
  parent_geno[, seq_len(5L)] <- 0
  mixed <- .b2_child(parent_geno["SX", ], parent_geno["DX", ])
  mixed[seq_len(5L)] <- 1
  mixed[6:10] <- NA_real_
  test_geno <- rbind(
    T_X1 = .b2_child(parent_geno["SX", ], parent_geno["DX", ]),
    T_X2 = .b2_child(parent_geno["SY", ], parent_geno["DY", ]),
    T_X3 = .b2_child(parent_geno["SZ", ], parent_geno["DZ", ]),
    T_F1 = .b2_child(parent_geno["S1", ], parent_geno["D1", ]),
    T_IMPOSSIBLE = rep(1, n_markers),
    T_MISS = rep(NA_real_, n_markers),
    T_MIX = mixed
  )
  ref_sib_geno <- rbind(
    A1 = .b2_child(parent_geno["S1", ], parent_geno["D1", ]),
    A2 = .b2_child(parent_geno["S2", ], parent_geno["D2", ])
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
    test_ids = c(
      "T_X1", "T_X2", "T_X3", "T_F1", "T_IMPOSSIBLE", "T_MISS", "T_MIX"
    ),
    population_af = rep(0.5, n_markers)
  )
}

.b2_catalog <- function(scenario) {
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

# The pair-level pool in production order: the registered crosses are removed
# and the remaining cross product keeps the sorted parent order.
.b2_pairs <- function(scenario) {
  parent_entries <- lapply(seq_len(nrow(scenario$parents)), function(index) {
    list(
      sire_id = scenario$parents$sire_id[[index]],
      dam_id = scenario$parents$dam_id[[index]]
    )
  })
  .reg_cross_candidates(
    data.frame(parent_id = sort(scenario$sire_ids), stringsAsFactors = FALSE),
    data.frame(parent_id = sort(scenario$dam_ids), stringsAsFactors = FALSE),
    parent_entries
  )
}

# Budget that yields exactly `columns` columns under the documented formula.
# The bounded fixed term carries the state twice: the state absorber holds the
# old and the new state at once while the block is absorbed. When a prior
# enables the second posterior pass, that pass's resident vectors and
# per-column working set are added too. The caller passes the number of
# shared-parent groups the fixture actually creates; leaving that out buys a
# wider block than the memory allows.
.b2_budget <- function(columns, n_test, n_marker, top_k = 5L, n_cand = 28L,
                       n_groups = 0L, backend = "R", posterior = TRUE) {
  fixed <- .cross_block_fixed_bytes(
    n_test,
    n_marker,
    backend,
    state_bytes = .cross_state_peak_bytes(
      n_test, top_k, n_cand, n_groups = n_groups
    ) + if (posterior) .posterior_fixed_bytes(n_test) else 0
  )
  per_column <- .bounded_column_bytes(n_test, n_marker) +
    if (posterior) .posterior_column_bytes(n_test) else 0
  ceiling(
    fixed +
      (columns * per_column + 0.5) / (1 - .cross_block_safety())
  )
}

# A minimal block-scan fixture whose only axes are the candidate parents and
# the marker count: one test, one registered pair, and a cross product of
# candidate sires and dams. Fixed-width IDs keep serialised sizes comparable
# across fixtures with different parent counts.
.b2_minimal_scan <- function(n_sire, n_dam, n_marker, seed = 1L) {
  set.seed(seed)
  sire_ids <- sprintf("S%03d", seq_len(n_sire))
  dam_ids <- sprintf("D%03d", seq_len(n_dam))
  parent_ids <- c(sire_ids, dam_ids)
  marker_ids <- sprintf("M%04d", seq_len(n_marker))
  genotype <- matrix(
    stats::rbinom(length(parent_ids) * n_marker, 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  genotype <- rbind(
    genotype,
    T1 = .b2_child(
      genotype[sire_ids[[1L]], ],
      genotype[dam_ids[[1L]], ]
    )
  )
  storage.mode(genotype) <- "numeric"
  candidates <- expand.grid(
    sire_id = sire_ids,
    dam_id = dam_ids,
    stringsAsFactors = FALSE
  )
  candidates <- candidates[
    !(candidates$sire_id == sire_ids[[1L]] &
        candidates$dam_id == dam_ids[[1L]]),
    ,
    drop = FALSE
  ]
  candidates$proposed_family_id <- paste0(
    "VIRTUAL:", candidates$sire_id, "x", candidates$dam_id
  )
  rownames(candidates) <- NULL
  list(
    genotype = genotype,
    candidates = candidates,
    test_ids = "T1",
    population_af = rep(0.5, n_marker),
    error_rate = rep(0.01, n_marker)
  )
}

# Runs one bounded block scan and records every object the dispatcher is given:
# the function (whose serialised form is what the socket transport exports) and
# each batch's task list. Those are the real transport objects, not the
# factory's inputs.
.b2_capture_scan <- function(scan, budget, lanes) {
  # The planner holds back two copies of the state on the bounded layout, so
  # one copy is passed here; `.b2_budget()` adds the peak (both copies) to the
  # fixed term for the same reason.
  state_bytes <- .cross_state_bytes(
    length(scan$test_ids), 5L, nrow(scan$candidates), n_groups = 0L
  )
  original <- .parallel_map
  seen <- list()
  testthat::local_mocked_bindings(
    .parallel_map = function(index, fun, n_cores, task_sizes = NULL,
                                  wrap = FALSE) {
      seen[[length(seen) + 1L]] <<- list(tasks = index, fun = fun)
      original(index, fun, n_cores, task_sizes, wrap)
    },
    .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
  )
  run <- .run_cross_blocks(
    genotype = scan$genotype,
    candidates = scan$candidates,
    test_ids = scan$test_ids,
    error_rate = scan$error_rate,
    population_af = scan$population_af,
    backend = "R",
    cross_block_bytes = budget,
    layout = "bounded",
    state_bytes = state_bytes,
    skip_conflict = TRUE,
    n_cores = lanes
  )
  list(seen = seen, run = run)
}

.b2_assign <- function(scenario, budget, store = FALSE, top_k = 5L,
                       priors = TRUE, trace = FALSE, error_rate = NULL,
                       candidates = NULL, backend = "R", n_cores = 1L,
                       messages = FALSE) {
  candidates <- if (is.null(candidates)) .b2_catalog(scenario) else candidates
  error_rate <- if (is.null(error_rate)) {
    rep(0.01, ncol(scenario$genotype))
  } else {
    error_rate
  }
  env <- if (trace) new.env(parent = emptyenv()) else NULL
  if (!is.null(env)) {
    env$columns <- list()
  }
  run <- function() {
    assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
      ref_sibs, test_ids = scenario$test_ids, candidate_parents = candidates,
    population_af = scenario$population_af, error_rate = error_rate, top_k = top_k,
    family_prior = if (priors) c(F1 = 0.45, F2 = 0.45) else NULL, unknown_prior = if (
    priors) 0.1 else NULL, backend = backend, n_cores = n_cores, control = list(
      min_effective_markers = 20L, store_full_matrices = store))
  }
  out <- withr::with_options(
    list(sibswift.cross_block_bytes = budget, sibswift.cross_posterior_trace = env),
    if (messages) run() else suppressMessages(run())
  )
  if (!is.null(env)) {
    attr(out, "trace") <- env$columns
  }
  out
}

# The strict comparator of design section 4.6.4.2: signed zero, NA and NaN
# are distinguished, not just the largest finite difference.
.b2_same <- function(left, right) {
  identical(left, right, num.eq = FALSE, single.NA = FALSE)
}

# Decision fields that carry no X columns: the bounded layout never builds
# them separately, so they must be identical in both layouts.
.b2_decision_fields <- c(
  "assignment", "topk", "background_loglik", "record_log_bf",
  "unknown_diagnostics", "preflight", "reference_check",
  "reference_family_table", "mode_table", "background_metadata",
  "new_mating_candidates", "provisional_parent_pairs",
  "cluster_self_only", "single_parent_cluster", "error_consistency"
)

# Public matrices that do carry X columns. The full layout has them; the
# bounded layout keeps only the registered (and latent) columns, so the
# comparison is made on the columns the bounded layout retains.
.b2_matrix_fields <- c(
  "conflict_matrix", "conflict_effective_marker_count", "ibs_matrix",
  "predictive_loglik_matrix", "paternal_half_sib_loglik_matrix",
  "maternal_half_sib_loglik_matrix", "relation_gap_matrix",
  "relationship_alternative_loglik", "top_alternative_relationship",
  "top_alternative_family", "shared_parent_annotation",
  "effective_marker_count", "effective_block_count",
  "relationship_effective_marker_count", "conditional_score_matrix",
  "reliability_matrix"
)

.b2_posterior_problems <- function(left, right) {
  problems <- character(0)
  # The tolerance is only for finite double probabilities. Check the column
  # structure first: a data frame class match does not make an integer column
  # interchangeable with a double one, and names or other attributes are part
  # of the contract too. A structural mismatch returns here, before any value
  # comparison.
  if (!identical(typeof(left), "double") ||
      !identical(typeof(right), "double")) {
    problems <- c(problems, "both columns must be double")
  }
  if (!identical(length(left), length(right))) {
    problems <- c(problems, "length")
  }
  if (!identical(attributes(left), attributes(right))) {
    problems <- c(problems, "attributes")
  }
  if (length(problems) > 0L) {
    return(problems)
  }

  both_zero <- !is.na(left) & !is.na(right) & left == 0 & right == 0
  if (!identical(
    sign(1 / left[both_zero]), sign(1 / right[both_zero])
  )) {
    problems <- c(problems, "signed zero")
  }
  if (!identical(is.na(left), is.na(right))) {
    problems <- c(problems, "NA pattern")
  }
  if (!identical(is.nan(left), is.nan(right))) {
    problems <- c(problems, "NaN pattern")
  }
  left_infinite <- is.infinite(left)
  right_infinite <- is.infinite(right)
  if (!identical(left_infinite, right_infinite)) {
    problems <- c(problems, "infinite pattern")
  } else if (any(left_infinite) && !identical(
    left[left_infinite], right[right_infinite]
  )) {
    # `is.infinite()` only records the position. Compare the signed values so
    # an Inf/-Inf swap cannot pass as an unchanged infinite pattern.
    problems <- c(problems, "infinite values")
  }

  # Apply the 1e-10 tolerance only where both sides are finite doubles. The
  # special values above are compared exactly, never through this difference.
  keep <- is.finite(left) & is.finite(right)
  difference <- if (any(keep)) {
    max(abs(left[keep] - right[keep]))
  } else {
    0
  }
  if (difference > 1e-10) {
    problems <- c(
      problems,
      paste("max absolute difference", format(difference, digits = 22))
    )
  }
  problems
}

.b2_expect_close_posterior <- function(full, bounded, field, label) {
  left <- full$assignment[[field]]
  right <- bounded$assignment[[field]]
  problems <- .b2_posterior_problems(left, right)
  testthat::expect_true(
    length(problems) == 0L,
    info = paste(label, field, paste(problems, collapse = "; "))
  )
}

.b2_expect_same <- function(full, bounded, label) {
  for (field in .b2_decision_fields) {
    if (field == "assignment") {
      # Design section 4.6.4.2 gives `top1_posterior` and
      # `unknown_posterior` a 1e-10 tolerance and requires every other
      # assignment column to match exactly. Compare the columns one at a time
      # so the tolerance is not silently applied to the identifiers and
      # decisions that share the data frame, nor exactness to the two columns
      # that have their own rule.
      testthat::expect_identical(
        names(full$assignment), names(bounded$assignment),
        info = paste(label, "assignment columns")
      )
      testthat::expect_identical(
        class(full$assignment), class(bounded$assignment),
        info = paste(label, "assignment class")
      )
      testthat::expect_identical(
        row.names(full$assignment), row.names(bounded$assignment),
        info = paste(label, "assignment row names")
      )
      shared <- setdiff(
        names(full$assignment),
        c("top1_posterior", "unknown_posterior")
      )
      for (column in shared) {
        testthat::expect_true(
          .b2_same(
            full$assignment[[column]],
            bounded$assignment[[column]]
          ),
          info = paste(label, "assignment column", column)
        )
      }
      next
    }
    testthat::expect_true(
      .b2_same(full[[field]], bounded[[field]]),
      info = paste(label, "decision field", field)
    )
  }
  for (field in .b2_matrix_fields) {
    kept <- colnames(bounded[[field]])
    testthat::expect_true(
      .b2_same(
        full[[field]][, kept, drop = FALSE],
        bounded[[field]]
      ),
      info = paste(label, "retained columns of", field)
    )
  }
  for (field in c("top1_posterior", "unknown_posterior")) {
    .b2_expect_close_posterior(full, bounded, field, label)
  }
}

.b2_expect_blocks <- function(result, n_cand, width) {
  table <- result$params$cross_blocks
  testthat::expect_identical(
    nrow(table),
    as.integer(ceiling(n_cand / width)),
    info = "block count"
  )
  testthat::expect_true(all(table$n_columns[-nrow(table)] == width))
}

# Posterior trace of design section 4.6.4.7 A: the accumulation order and
# the per-column coverage, checked independently of the numeric result. Each
# event is written inside the real accumulation loop, immediately before the
# compensated update of that one column, and carries the frozen block the
# column belongs to. `block_widths` is the first pass's plan; when supplied,
# the second pass must group its columns the same way.
.b2_trace_kinds <- function(trace) {
  vapply(trace, `[[`, character(1), "kind")
}

.b2_trace_ids <- function(trace) {
  vapply(trace, `[[`, character(1), "id")
}

.b2_trace_blocks <- function(trace) {
  vapply(trace, `[[`, integer(1), "block")
}

.b2_trace_ok <- function(trace, registered, x_ids, trailing = character(0),
                         block_widths = NULL) {
  kinds <- .b2_trace_kinds(trace)
  ids <- .b2_trace_ids(trace)
  expected_kinds <- c(
    rep("registered", length(registered)),
    rep("x", length(x_ids)),
    rep("trailing", length(trailing)),
    "unknown"
  )
  if (!identical(kinds, expected_kinds)) {
    return(FALSE)
  }
  expected_ids <- c(registered, x_ids, trailing, NA_character_)
  if (!identical(ids, expected_ids)) {
    return(FALSE)
  }
  x_blocks <- .b2_trace_blocks(trace)[kinds == "x"]
  if (length(x_blocks) > 0L && anyNA(x_blocks)) {
    return(FALSE)
  }
  if (!is.null(block_widths)) {
    widths <- if (length(x_blocks) == 0L) {
      integer(0)
    } else {
      rle(x_blocks)$lengths
    }
    if (!identical(as.integer(widths), as.integer(block_widths))) {
      return(FALSE)
    }
  }
  TRUE
}

test_that("the strict comparator keeps signed zero, NA and NaN apart", {
  expect_true(.b2_same(0, 0))
  expect_false(.b2_same(0, -0))
  expect_false(.b2_same(NA_real_, NaN))
  expect_false(.b2_same(Inf, -Inf))
  expect_false(.b2_same(c(1, NA), c(1, 2)))
  # A tolerance would hide this difference, which is exactly why it may not
  # be applied to the exact layout (design section 4.6.4.7 A).
  nearly <- 2 + 4.440892098500626e-16
  expect_false(.b2_same(2, nearly))
  expect_lt(abs(2 - nearly), 1e-10)
})

test_that("the posterior comparator checks structure and special values", {
  state <- function(top1) {
    list(assignment = list(top1_posterior = top1, unknown_posterior = 0.5))
  }
  compare <- function(left, right) {
    .b2_expect_close_posterior(
      state(left), state(right), "top1_posterior", "comparator unit"
    )
  }

  # Identical finite and non-finite columns still pass: the extra checks must
  # reject a changed special value, not the special value itself.
  compare(
    c(0, 0.5, Inf, -Inf, NA_real_, NaN),
    c(0, 0.5, Inf, -Inf, NA_real_, NaN)
  )
  # The two review counterexamples first: an infinity sign change and an
  # integer column that would otherwise compare equal after coercion.
  expect_failure(compare(Inf, -Inf))
  expect_failure(compare(c(0, 1), c(0L, 1L)))
  # The reverse checks the design already requires, now through the real
  # helper rather than only through the strict data-frame comparator.
  expect_failure(compare(0, -0))
  expect_failure(compare(NA_real_, NaN))
  expect_failure(compare(0.5, 0.5 + 2e-10))
  expect_failure(compare(c(0.5, 0.5), 0.5))
  expect_failure(compare(structure(0.5, names = "a"), 0.5))
})

test_that("the decision columns are not covered by the posterior tolerance", {
  # The two posterior columns have the 1e-10 exception; every other assignment
  # column goes through the exact comparator. A changed family label must
  # therefore stay a failure even when both posteriors are unchanged.
  state <- function(family) {
    data.frame(
      individual_id = c("I1", "I2"),
      top1_posterior = c(0.5, 0.25),
      unknown_posterior = c(0.5, 0.75),
      assigned_family = family,
      stringsAsFactors = FALSE
    )
  }
  expect_true(.b2_same(
    state(c("F1", "F2")), state(c("F1", "F2"))
  ))
  expect_false(.b2_same(
    state(c("F1", "F2")), state(c("F1", "F3"))
  ))
})

test_that("the reference check normalizer keeps the 0.95 boundary unchanged", {
  # C-NUMERIC-REVIEW CNR-1: 1,025 families, three reference siblings, two peers, a
  # two-parent record, 100 effective markers and the default 0.05 mislabel
  # prior. The alternative log Bayes factors put the recorded family at the
  # 0.95 threshold in exact arithmetic. The original `sum()` normalizer
  # rounds it just below on x86 (AMBIGUOUS), while a blockwise denominator
  # rounds it just above (CONFIRMED). Where `sum()` is a plain double, the
  # original value itself lands just above; the expectation below therefore
  # follows the original value instead of hard-coding one platform's side.
  n_alternative <- 1024L
  family_ids <- paste0("F", seq_len(n_alternative + 1L))
  alternative_log_bf <- 100 +
    log((1 / 19) / n_alternative) +
    log1p(-0.05) -
    log(0.05 / (n_alternative + 1L))
  log_bf <- c(100, rep(alternative_log_bf, n_alternative))
  ref_sib_ids <- paste0("I", seq_len(3L))
  log_bf_matrix <- matrix(
    rep(log_bf, times = length(ref_sib_ids)),
    nrow = length(ref_sib_ids),
    byrow = TRUE,
    dimnames = list(ref_sib_ids, family_ids)
  )
  effective_marker_count <- matrix(
    100L,
    nrow = length(ref_sib_ids),
    ncol = length(family_ids),
    dimnames = list(ref_sib_ids, family_ids)
  )
  ref_sibs <- data.frame(
    individual_id = ref_sib_ids,
    family_id = rep(family_ids[[1L]], length(ref_sib_ids)),
    weight = 1,
    stringsAsFactors = FALSE
  )
  classified <- .classify_ref_sib_scores(
    ref_sibs = ref_sibs,
    log_bf_matrix = log_bf_matrix,
    effective_marker_count = effective_marker_count,
    peer_count = 2L,
    parent_count = 2L,
    ref_sib_mislabel_prior = 0.05,
    tau_ref_sib_bf = log(100),
    tau_ref_sib_gap_bf = log(10),
    min_ref_sib_posterior = 0.95,
    min_effective_markers = 20L
  )

  # Rebuild the recorded-family posterior with the original normalizer: the
  # same priors, the same finite maximum, and `sum()` as the denominator.
  log_prior <- rep(
    log(0.05 / length(family_ids)), length(family_ids) + 1L
  )
  names(log_prior) <- c(family_ids, "UNKNOWN")
  log_prior[[family_ids[[1L]]]] <- log1p(-0.05)
  hypothesis_bf <- c(stats::setNames(log_bf, family_ids), UNKNOWN = 0)
  log_weight <- hypothesis_bf + log_prior
  finite <- is.finite(log_weight)
  weight <- exp(log_weight[finite] - max(log_weight[finite]))
  original_posterior <- weight[[family_ids[[1L]]]] / sum(weight)
  original_status <- if (original_posterior >= 0.95) {
    "CONFIRMED"
  } else {
    "AMBIGUOUS"
  }

  expect_equal(
    classified$recorded_family_posterior,
    rep(original_posterior, length(ref_sib_ids)),
    tolerance = 0
  )
  expect_identical(
    classified$status, rep(original_status, length(ref_sib_ids))
  )
  if (.Machine$sizeof.longdouble > 8) {
    expect_identical(original_status, "AMBIGUOUS")
    expect_true(original_posterior < 0.95)
  }
})

test_that("the compensated accumulator is exact where a plain sum is not", {
  # Classic cancellation: 1e16, 1, -1e16. The compensation keeps the 1.
  first <- .neumaier_add(0, 0, 1e16)
  second <- .neumaier_add(first$total, first$compensation, 1)
  third <- .neumaier_add(second$total, second$compensation, -1e16)
  expect_identical(third$total, 0)
  expect_identical(third$total + third$compensation, 1)

  # The scalar fast path and the vector path are the same arithmetic.
  scalar <- .ordered_weight_add(0, 0, 2, 2)
  vector <- .ordered_weight_add(0, 0, c(2), c(2))
  expect_identical(scalar, vector)
  expect_identical(scalar$total + scalar$compensation, 1)

  # The function updates each candidate element by element, so a vector of
  # log weights returns one entry per candidate. Non-finite log weights count
  # as weight zero, exactly like the full-column normalizer; `-Inf` must not
  # turn the total into NaN.
  updated <- .ordered_weight_add(0, 0, c(NA, NaN, -Inf, 0), 0)
  expect_identical(updated$total, c(0, 0, 0, 1))
  expect_identical(updated$compensation, c(0, 0, 0, 0))
})

test_that("top two and block extremes keep the earlier tie and the larger near tie", {
  empty <- list(
    first = -Inf,
    first_index = NA_integer_,
    second = -Inf,
    second_index = NA_integer_
  )
  exact <- .cross_top_two(
    matrix(c(2, 2, 1, 1), nrow = 1L),
    1:4,
    empty
  )
  expect_identical(exact$first_index, 1L)
  expect_identical(exact$second_index, 2L)

  near <- .cross_top_two(
    matrix(c(2, 2 + 5e-11), nrow = 1L),
    1:2,
    empty
  )
  expect_identical(near$first_index, 2L)
  expect_identical(near$second_index, 1L)

  # NA is -Inf for the maximum and absent for the second place.
  missing <- .cross_top_two(
    matrix(c(NA, -Inf, -Inf, NA), nrow = 1L),
    1:2,
    empty
  )
  expect_identical(missing$first, -Inf)
  expect_identical(missing$second, -Inf)

  # A one-column block has no second place.
  single <- .cross_top_two(matrix(3, nrow = 1L), 1L, empty)
  expect_identical(single$first, 3)
  expect_identical(single$second, -Inf)
  expect_true(is.na(single$second_index))

  # Cross-block merge: the later block wins; its second value ties the
  # earlier block's first, and the earlier column keeps the second place.
  merged <- .cross_top_two(
    matrix(c(3, 2), nrow = 1L),
    3:4,
    list(
      first = 2,
      first_index = 1L,
      second = 1,
      second_index = 2L
    )
  )
  expect_identical(merged$first_index, 3L)
  expect_identical(merged$second_index, 1L)

  # A block value that ties the running maximum keeps the earlier candidate,
  # and `count` accumulates the finite values as a double.
  extreme <- .cross_state_extreme(
    matrix(c(5, 4, 1, 5), nrow = 2L, byrow = TRUE),
    c(5, 5),
    c(1L, 2L),
    c(0, 0),
    10L
  )
  expect_identical(extreme$candidate, c(1L, 2L))
  expect_identical(extreme$count, c(2, 2))

  # A new maximum takes the block column, and `offset` maps it to the
  # candidate's global position.
  new_maximum <- .cross_state_extreme(
    matrix(c(5, 4, 1, 6), nrow = 2L, byrow = TRUE),
    c(0, 0),
    c(NA_integer_, NA_integer_),
    c(0L, 0L),
    10L
  )
  expect_identical(new_maximum$max, c(5, 6))
  expect_identical(new_maximum$candidate, c(11L, 12L))
  expect_identical(new_maximum$count, c(2, 2))

  skipped <- .cross_state_extreme(
    matrix(c(NA, -Inf), nrow = 1L),
    7,
    3L,
    1L,
    0L
  )
  expect_identical(skipped$max, 7)
  expect_identical(skipped$candidate, 3L)
  # `-Inf` is a value, so the row counter includes it; only `NA` is skipped.
  expect_identical(skipped$count, 2)

  # The latent alternative keeps the earlier block on an exact tie and skips
  # a block with no columns.
  winner <- .latent_block_winner(list(
    list(value = c(1, 2), family = c("A", "A"), type = "PHS", n_columns = 1L),
    list(value = c(1, 3), family = c("B", "B"), type = "MHS", n_columns = 0L),
    list(value = c(1, 3), family = c("C", "C"), type = "PHS", n_columns = 1L)
  ))
  expect_identical(winner$value, c(1, 3))
  expect_identical(winner$family, c("A", "C"))
  expect_identical(winner$type, c("PHS", "PHS"))
})

test_that("the million-candidate scan holds 1e-10 with the winner first, middle and last", {
  n <- 1000000L
  small <- 100 + log(1.1e-16)
  positions <- c(1L, n %/% 2L, n)
  log_weight <- matrix(small, nrow = n, ncol = length(positions))
  for (column in seq_along(positions)) {
    log_weight[positions[[column]], column] <- 100
  }
  maximum <- rep(100, length(positions))
  reference <- vapply(
    seq_along(positions),
    function(column) {
      .norm_assign_log_weights(
        log_weight[, column]
      )[positions[[column]]]
    },
    numeric(1)
  )
  weight <- exp(log_weight - rep(maximum, each = n))
  # Every non-winning weight is identical, so the exact denominator of the
  # double-precision weights has a closed form. It is the independent truth
  # for the full-column sum, the sequential control and the compensated scan;
  # using the full-column result as its own reference would not detect a
  # platform-accumulator error.
  closed_denominator <- 1 + (n - 1) * exp(small - 100)
  closed_posterior <- 1 / closed_denominator

  total <- numeric(length(positions))
  compensation <- numeric(length(positions))
  plain <- numeric(length(positions))
  for (row in seq_len(n)) {
    updated <- .ordered_weight_add(
      total,
      compensation,
      log_weight[row, ],
      maximum
    )
    total <- updated$total
    compensation <- updated$compensation
    plain <- plain + weight[row, ]
  }
  compensated <- 1 / (total + compensation)
  uncompensated <- 1 / plain

  for (column in seq_along(positions)) {
    difference <- abs(compensated[[column]] - reference[[column]])
    expect_true(
      difference <= 1e-10,
      info = paste(
        "winner at", positions[[column]], "max difference",
        format(difference, digits = 22)
      )
    )
    # The full-column normalizer and the compensated scan must both agree with
    # the closed-form value, not merely with each other.
    expect_true(
      abs(reference[[column]] - closed_posterior) <= 1e-12,
      info = paste(
        "winner at", positions[[column]], "full-column distance from truth",
        format(abs(reference[[column]] - closed_posterior), digits = 22)
      )
    )
    expect_true(
      abs(compensated[[column]] - closed_posterior) <= 1e-10,
      info = paste(
        "winner at", positions[[column]], "compensated distance from truth",
        format(abs(compensated[[column]] - closed_posterior), digits = 22)
      )
    )
  }
  # The control: with the winner first, a plain running sum exceeds the
  # criterion, which is why the bounded scan accumulates with compensation.
  expect_gt(
    abs(uncompensated[[1L]] - closed_posterior),
    1e-10,
    label = format(abs(uncompensated[[1L]] - closed_posterior), digits = 22)
  )
})

test_that("block-local summation is caught by the numeric rule or the state sequence", {
  n <- 100000L
  log_weight <- 100 + log(1.1e-16 * seq_len(n) / n)
  maximum <- max(log_weight)
  weight <- exp(log_weight - maximum)
  reference <- .norm_assign_log_weights(log_weight)[[n]]

  total <- 0
  compensation <- 0
  sequential <- numeric(n)
  for (row in seq_len(n)) {
    updated <- .ordered_weight_add(
      total, compensation, log_weight[[row]], maximum
    )
    total <- updated$total
    compensation <- updated$compensation
    sequential[[row]] <- total + compensation
  }
  sequential_value <- 1 / (total + compensation)
  expect_lte(abs(sequential_value - reference), 1e-10)

  # A block-local implementation computes each block with `sum()` and adds
  # the block totals. For block sizes 2 and 100 the final value is still
  # within 1e-10, so the numeric rule alone would miss it; the accumulation
  # state after every column is the independent check that catches it.
  for (block_size in c(2L, 100L)) {
    block_total <- 0
    block_state <- numeric(n)
    for (boundary in seq(block_size, n, by = block_size)) {
      first <- boundary - block_size + 1L
      block_total <- block_total + sum(weight[first:boundary])
      block_state[first:boundary] <- block_total
    }
    block_value <- 1 / block_total
    expect_true(
      abs(block_value - reference) <= 1e-10,
      info = paste("block size", block_size, "numeric rule alone")
    )
    expect_gt(
      sum(sequential != block_state),
      0,
      label = paste("block size", block_size, "state sequence")
    )
  }
})

test_that("the bounded layout matches the full layout at every block width", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)

  full <- .b2_assign(scenario, Inf, store = TRUE)
  expect_identical(full$params$x_layout, "full")
  # Two registered crosses are removed from the 30-pair cross product.
  n_cand <- full$params$n_mating_candidates_examined
  expect_identical(n_cand, 28L)
  expect_identical(full$params$n_latent_parent_nodes, 0L)

  # More than two X candidates win in the same run.
  winners <- stats::setNames(
    full$assignment$top1_family,
    full$assignment$individual_id
  )[c("T_X1", "T_X2", "T_X3")]
  expect_identical(
    unname(winners),
    c("VIRTUAL:SXxDX", "VIRTUAL:SYxDY", "VIRTUAL:SZxDZ")
  )
  expect_identical(
    unname(full$assignment$pair_gap_log_bf[
      full$assignment$individual_id == "T_X1"
    ]),
    0
  )

  params <- setdiff(
    names(full$params),
    c("cross_block_bytes", "store_full_matrices", "x_layout", "cross_blocks")
  )
  for (columns in c(1L, 2L, 3L, 100L)) {
    budget <- .b2_budget(columns, n_test, n_marker, n_cand = n_cand)
    bounded <- .b2_assign(scenario, budget)
    label <- paste("bounded width", columns)
    expect_identical(bounded$params$x_layout, "bounded")
    expect_identical(bounded$params$store_full_matrices, FALSE)
    expect_identical(bounded$params$cross_block_bytes, as.numeric(budget))
    expect_identical(bounded$params$n_mating_candidates_examined, 28L)
    .b2_expect_blocks(bounded, n_cand, min(columns, n_cand))
    .b2_expect_same(full, bounded, label)
    for (field in params) {
      left <- full$params[[field]]
      right <- bounded$params[[field]]
      if (identical(field, "native_status")) {
        left <- strip_native_counts_status(left)
        right <- strip_native_counts_status(right)
      }
      expect_true(
        .b2_same(left, right),
        info = paste(label, "param", field)
      )
    }
  }

  # The retained records are not truncated when top_k grows or shrinks.
  for (k in c(1L, 2L, 30L)) {
    reference <- .b2_assign(scenario, Inf, store = TRUE, top_k = k)
    budget <- .b2_budget(3L, n_test, n_marker, top_k = k, n_cand = n_cand)
    plan <- .cross_block_columns(
      n_cand, n_test, n_marker, budget, "R", "bounded",
      state_bytes = .cross_state_bytes(n_test, k, n_cand),
      posterior = TRUE
    )
    bounded <- .b2_assign(scenario, budget, top_k = k)
    .b2_expect_same(reference, bounded, paste("bounded top_k", k))
    .b2_expect_blocks(bounded, n_cand, plan$block_columns)
  }
})

test_that("truncating the retained X records is caught by the public top-k", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE, top_k = 5L)
  n_cand <- full$params$n_mating_candidates_examined
  expect_identical(nrow(full$topk[["T_X3"]]), 5L)

  budget <- .b2_budget(3L, n_test, n_marker, top_k = 5L, n_cand = n_cand)
  truncated <- withr::with_options(
    list(sibswift.cross_block_bytes = budget),
    {
      testthat::local_mocked_bindings(
        .cross_state_slots = function(top_k, n_candidates) {
          min(2L, as.integer(n_candidates))
        },
        .package = test_pkg_name()
      )
      .b2_assign(scenario, budget, top_k = 5L)
    }
  )
  # Two X records survive beside the two registered families; the full run
  # publishes five records. The public top-k catches the truncation.
  expect_identical(nrow(truncated$topk[["T_X3"]]), 4L)
  expect_false(.b2_same(full$topk, truncated$topk))
})

test_that("the posterior trace covers every column in the original order", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  registered <- colnames(full$score_matrix)
  registered <- registered[!grepl("^VIRTUAL:", registered)]
  x_ids <- grep("^VIRTUAL:", colnames(full$score_matrix), value = TRUE)

  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)
  bounded <- .b2_assign(scenario, budget, trace = TRUE)
  trace <- attr(bounded, "trace")
  widths <- bounded$params$cross_blocks$n_columns
  # One event per accumulated column, in the original order, and the X events
  # grouped into exactly the blocks the first pass froze.
  expect_true(.b2_trace_ok(trace, registered, x_ids, block_widths = widths))
  kinds <- .b2_trace_kinds(trace)
  expect_identical(sum(kinds == "x"), n_cand)
  expect_identical(.b2_trace_ids(trace)[kinds == "x"], x_ids)
  expect_identical(
    as.integer(rle(.b2_trace_blocks(trace)[kinds == "x"])$lengths),
    as.integer(widths)
  )

  # Negative controls: a dropped, duplicated or reordered column event must
  # each be rejected by the same check.
  x_positions <- which(kinds == "x")
  dropped <- trace[-x_positions[[1L]]]
  duplicated <- append(
    trace,
    list(trace[[x_positions[[2L]]]]),
    after = x_positions[[2L]]
  )
  reordered <- trace
  reordered[[x_positions[[1L]]]] <- trace[[x_positions[[2L]]]]
  reordered[[x_positions[[2L]]]] <- trace[[x_positions[[1L]]]]
  expect_false(.b2_trace_ok(
    dropped, registered, x_ids, block_widths = widths
  ))
  expect_false(.b2_trace_ok(
    duplicated, registered, x_ids, block_widths = widths
  ))
  expect_false(.b2_trace_ok(
    reordered, registered, x_ids, block_widths = widths
  ))
  # The block grouping is a separate load-bearing check: keeping every column
  # in order but relabelling which block it came from must still fail.
  relabelled <- trace
  for (position in x_positions) {
    relabelled[[position]]$block <- 1L
  }
  expect_false(.b2_trace_ok(
    relabelled, registered, x_ids, block_widths = widths
  ))
})

test_that("the second posterior pass keeps the first pass's frozen plan", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario(n_markers = 80L)
  # Fifty-five test rows: the surviving state (23,760 bytes) is larger than
  # one candidate column of the bounded layout (14,364 bytes), so a second
  # pass that forgot the state would buy wider blocks than the first pass.
  extra <- scenario$genotype[
    rep(scenario$test_ids, length.out = 55L), , drop = FALSE
  ]
  rownames(extra) <- paste0("REPEAT_TEST_", seq_len(nrow(extra)))
  keep <- !rownames(scenario$genotype) %in% scenario$test_ids
  scenario$genotype <- rbind(scenario$genotype[keep, , drop = FALSE], extra)
  scenario$test_ids <- rownames(extra)
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)

  state_bytes <- .cross_state_bytes(n_test, 5L, 28L)
  state_peak_bytes <- .cross_state_peak_bytes(n_test, 5L, 28L)
  expect_identical(state_peak_bytes, 2 * state_bytes)
  expect_gt(state_bytes, .bounded_column_bytes(n_test, n_marker))

  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  expect_identical(n_cand, 28L)
  # The budget is the one a second pass that charged the state once (with the
  # transient copy already counted) would use to buy three columns; the first
  # pass also charges the posterior terms and freezes two.
  budget <- .b2_budget(
    3L, n_test, n_marker, n_cand = n_cand, posterior = FALSE
  )
  bounded <- .b2_assign(scenario, budget, trace = TRUE)

  expect_identical(bounded$params$cross_state_bytes, state_bytes)
  expect_identical(bounded$params$cross_state_peak_bytes, state_peak_bytes)
  expect_gt(bounded$params$cross_posterior_bytes, 0)
  expect_identical(
    as.integer(bounded$params$cross_blocks$n_columns),
    rep(2L, 14L)
  )
  kinds <- .b2_trace_kinds(attr(bounded, "trace"))
  blocks <- .b2_trace_blocks(attr(bounded, "trace"))[kinds == "x"]
  expect_identical(
    as.integer(rle(blocks)$lengths),
    as.integer(bounded$params$cross_blocks$n_columns)
  )
  # The arithmetic that used to go wrong: a plan that charges the state but
  # not the posterior pass fits three columns, while the first pass froze
  # two. Charging both terms keeps the second pass at two.
  unaccounted <- .cross_block_columns(
    28L, n_test, n_marker, budget, "R", "bounded",
    state_bytes = state_bytes
  )
  accounted <- .cross_block_columns(
    28L, n_test, n_marker, budget, "R", "bounded",
    state_bytes = state_bytes, posterior = TRUE
  )
  expect_identical(unaccounted$block_columns, 3L)
  expect_identical(accounted$block_columns, 2L)
  # The reused width must fit the same budget once the state and the posterior
  # pass are both charged, after the same safety margin the planner applies.
  fixed <- .cross_block_fixed_bytes(
    n_test, n_marker, "R",
    state_bytes = state_peak_bytes + .posterior_fixed_bytes(n_test)
  )
  per_column <- .bounded_column_bytes(n_test, n_marker) +
    .posterior_column_bytes(n_test)
  expect_lte(
    fixed + 2L * per_column / (1 - .cross_block_safety()),
    budget
  )

  .b2_expect_same(full, bounded, "frozen plan with priors")
})

test_that("a near-budget plan reserves the state absorber's transient copy", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE, priors = FALSE)
  n_cand <- full$params$n_mating_candidates_examined
  expect_identical(n_cand, 28L)

  state_bytes <- .cross_state_bytes(n_test, 5L, n_cand)
  state_peak_bytes <- .cross_state_peak_bytes(n_test, 5L, n_cand)
  per_column <- .bounded_column_bytes(n_test, n_marker)
  # The old accounting charged one state copy and bought exactly three
  # columns at this budget. The state is small enough that the budget sits on
  # a column boundary: subtracting the transient copy removes one column.
  one <- .cross_block_fixed_bytes(
    n_test, n_marker, "R", state_bytes = state_bytes
  )
  budget <- ceiling(
    one + (3 * per_column + 0.5) / (1 - .cross_block_safety())
  )
  expect_identical(
    as.integer(floor((budget - one) * (1 - .cross_block_safety()) /
      per_column)),
    3L
  )
  two <- .cross_block_fixed_bytes(
    n_test, n_marker, "R", state_bytes = state_peak_bytes
  )
  expect_identical(
    .cross_block_columns(
      n_cand, n_test, n_marker, budget, "R", "bounded",
      state_bytes = state_bytes
    )$block_columns,
    2L
  )
  # Two columns fit the declared cap once both copies are counted; three do
  # not, so the old plan would have run past the cap at the transient peak.
  expect_lte(
    two + 2 * per_column / (1 - .cross_block_safety()),
    budget
  )
  expect_gt(
    two + 3 * per_column / (1 - .cross_block_safety()),
    budget
  )

  # The real run freezes two columns at that budget and still matches the
  # full layout value for value; the run record keeps both state sizes.
  bounded <- .b2_assign(scenario, budget, priors = FALSE)
  .b2_expect_blocks(bounded, n_cand, 2L)
  expect_identical(bounded$params$cross_state_bytes, state_bytes)
  expect_identical(bounded$params$cross_state_peak_bytes, state_peak_bytes)
  .b2_expect_same(full, bounded, "near-budget transient state")
})

test_that("the documented dimensions charge both state copies", {
  n_test <- 30000L
  n_marker <- 100L
  n_candidates <- 10000L
  n_groups <- 100L
  budget <- 512 * 1024^2
  resident <- .cross_state_bytes(
    n_test, 5L, n_candidates, n_groups = n_groups
  )
  peak <- .cross_state_peak_bytes(
    n_test, 5L, n_candidates, n_groups = n_groups
  )
  expect_identical(peak, 2 * resident)
  per_column <- .bounded_column_bytes(n_test, n_marker) +
    .posterior_column_bytes(n_test)
  fixed <- .cross_block_fixed_bytes(
    n_test, n_marker, "cpp",
    state_bytes = peak + .posterior_fixed_bytes(n_test)
  )
  plan <- .cross_block_columns(
    n_candidates, n_test, n_marker, budget, "cpp", "bounded",
    state_bytes = resident, posterior = TRUE
  )
  expect_identical(plan$block_columns, 11L)
  expect_lte(fixed + plan$block_columns * per_column, budget)
  expect_gt(
    fixed + (plan$block_columns + 1L) * per_column /
      (1 - .cross_block_safety()),
    budget
  )
  # The single-copy accounting would buy 39 columns; at the transient peak
  # that plan needs one more state than the budget holds.
  fixed_one <- .cross_block_fixed_bytes(
    n_test, n_marker, "cpp",
    state_bytes = resident + .posterior_fixed_bytes(n_test)
  )
  old_columns <- floor(
    (budget - fixed_one) * (1 - .cross_block_safety()) / per_column
  )
  expect_identical(as.integer(old_columns), 39L)
  expect_gt(fixed_one + old_columns * per_column + resident, budget)
})

test_that("the FS count is per test when valid and all-NA rows share a block", {
  tests <- c("OBSERVED", "ALL_NA")
  x_ids <- c("X1", "X2")
  values <- matrix(c(1, NA, 2, NA), 2L, dimnames = list(tests, x_ids))
  counts <- matrix(c(10L, 0L, 10L, 0L), 2L, dimnames = dimnames(values))
  scored <- list(
    loglik = values,
    log_bf = values,
    effective = counts,
    relationship_effective = counts,
    conflict = values,
    conflict_effective = counts,
    paternal_half_sib_loglik = values,
    maternal_half_sib_loglik = values
  )
  state <- .cross_state_absorb(
    .cross_state_new(tests, x_ids, 2L),
    1:2,
    x_ids,
    scored
  )
  # Row one has two valid values and row two has none. A block-wide total
  # would report two for both rows. (`rowSums()` returns a double vector, the
  # same type the full layout's `count` fields carry.)
  expect_identical(unname(state$fs_count), c(2, 0))

  # The L alternative with named FS and parent reuse enabled: the all-NA row
  # keeps the full layout's missing rule instead of seeing a phantom FS
  # alternative.
  base <- matrix(c(0, NA), 2L, 1L, dimnames = list(tests, "R1"))
  predictive <- list(
    predictive_loglik_matrix = base,
    paternal_half_sib_loglik_matrix = base,
    maternal_half_sib_loglik_matrix = base,
    background_loglik = stats::setNames(c(0, NA), tests),
    node_type = c(
      R1 = "registered_cross",
      X1 = "new_mating_candidate",
      X2 = "new_mating_candidate"
    )
  )
  full <- predictive
  for (field in c(
    "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix",
    "maternal_half_sib_loglik_matrix"
  )) {
    full[[field]] <- cbind(full[[field]], values)
  }
  latent_values <- matrix(
    c(1, NA), 2L, 1L,
    dimnames = list(tests, "LATENT:R1")
  )
  latent <- list(
    predictive_loglik_matrix = latent_values,
    paternal_half_sib_loglik_matrix = latent_values,
    maternal_half_sib_loglik_matrix = latent_values
  )
  nodes <- data.frame(
    family_id = "R1",
    node_id = "LATENT:R1",
    known_role = "dam",
    stringsAsFactors = FALSE
  )
  family_ids <- c("R1", "X1", "X2", "LATENT:R1")
  mode_table <- data.frame(
    family_id = family_ids,
    has_sire = c(TRUE, TRUE, TRUE, FALSE),
    has_dam = TRUE,
    n_ref_sibs = c(1L, 0L, 0L, 1L),
    stringsAsFactors = FALSE
  )
  reference_family_table <- data.frame(
    family_id = family_ids,
    equivalence_id = c("EQ1", "EQX1", "EQX2", "EQ1"),
    stringsAsFactors = FALSE
  )
  topology <- .relationship_topology(
    family_ids = family_ids,
    mode_table = mode_table,
    parent_entries = list(),
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  )
  reference <- .latent_alternative(
    full, latent, nodes, TRUE,
    topology = topology,
    family_ids = family_ids,
    reference_family_table = reference_family_table
  )
  bounded <- .latent_alternative(
    predictive, latent, nodes, TRUE,
    x_state = state,
    topology = topology,
    family_ids = family_ids,
    reference_family_table = reference_family_table
  )
  expect_true(.b2_same(reference$alternative_loglik, bounded$alternative_loglik))
  expect_true(.b2_same(reference$relationship, bounded$relationship))
  expect_true(.b2_same(reference$family_id, bounded$family_id))
  expect_true(.b2_same(reference$relation_gap, bounded$relation_gap))
  expect_true(is.na(reference$alternative_loglik[2L, 1L]))
  expect_true(is.na(bounded$alternative_loglik[2L, 1L]))
  expect_identical(bounded$relationship[2L, 1L], NA_character_)
  expect_identical(bounded$family_id[2L, 1L], NA_character_)
})

test_that("a corrupted column order in the real second pass is rejected", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  registered <- colnames(full$score_matrix)
  registered <- registered[!grepl("^VIRTUAL:", registered)]
  x_ids <- grep("^VIRTUAL:", colnames(full$score_matrix), value = TRUE)
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)

  reference <- .b2_assign(scenario, budget, trace = TRUE)
  widths <- reference$params$cross_blocks$n_columns
  expect_true(.b2_trace_ok(
    attr(reference, "trace"), registered, x_ids,
    block_widths = widths
  ))

  corrupt <- function(order) {
    testthat::with_mocked_bindings(
      .cross_posterior_order = order,
      .package = test_pkg_name(),
      .b2_assign(scenario, budget, trace = TRUE)
    )
  }
  # The second pass itself refuses an order that is not the block's 1..n
  # sequence, before any column is accumulated.
  expect_error(
    corrupt(function(n_columns) seq_len(n_columns)[-1L]),
    "columns once"
  )
  expect_error(
    corrupt(function(n_columns) c(seq_len(n_columns), n_columns)),
    "columns once"
  )
  expect_error(
    corrupt(function(n_columns) rev(seq_len(n_columns))),
    "columns once"
  )
})

test_that("a merged block in the real second pass is rejected", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)

  merge_two <- function(blocks) {
    if (nrow(blocks) < 2L) {
      return(blocks)
    }
    merged <- blocks[1L, , drop = FALSE]
    merged$last_column <- blocks$last_column[[2L]]
    merged$n_columns <- merged$last_column - merged$first_column + 1L
    merged$last_family_id <- blocks$last_family_id[[2L]]
    merged$block <- 1L
    rest <- blocks[-c(1L, 2L), , drop = FALSE]
    rest$block <- seq_len(nrow(rest)) + 1L
    rbind(merged, rest)
  }
  # The merged plan still covers every column in order, so only the identity
  # check against the frozen plan can catch it: the second pass refuses to
  # read a plan the first pass did not measure.
  testthat::with_mocked_bindings(
    .cross_posterior_blocks = merge_two,
    .package = test_pkg_name(),
    expect_error(
      .b2_assign(scenario, budget, trace = TRUE),
      "first pass's block plan"
    )
  )
})

test_that("the exact comparator rejects a last-bit full-path posterior", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  reference <- .b2_assign(scenario, Inf, store = TRUE)
  original <- .assignment_posterior
  testthat::local_mocked_bindings(
    .assignment_posterior = function(score, enabled) {
      out <- original(score, enabled)
      finite <- is.finite(out$family)
      out$family[finite] <- out$family[finite] + .Machine$double.eps
      out
    },
    .package = test_pkg_name()
  )
  nudged <- .b2_assign(scenario, Inf, store = TRUE)
  left <- reference$assignment$top1_posterior
  right <- nudged$assignment$top1_posterior
  keep <- is.finite(left) & is.finite(right)
  difference <- max(abs(left[keep] - right[keep]))
  # A last-bit change is far below the 1e-10 posterior tolerance and would
  # pass it; the exact comparator is what the full layout requires.
  expect_gt(difference, 0)
  expect_lt(difference, 1e-10)
  .b2_expect_close_posterior(
    reference, nudged, "top1_posterior", "last-bit full path"
  )
  expect_false(.b2_same(reference$assignment, nudged$assignment))
})

# ============================================================================
# Path c: bounded parallel dispatch (design 4.6.4.5)
# ============================================================================
# The block loop hands batches of at most one block per lane to worker
# processes, consumes them in block order and releases each batch before the
# next dispatch. The decision stage cuts the test axis and merges by position.
# Neither route may change a value: the tests below compare the serial result
# with the dispatched one field by field (`num.eq = FALSE`, so +0/-0 and
# NA/NaN are distinguished), then the socket backend, and finally the failure
# and nesting behaviour.

# The decision stage's inputs, built here rather than simulated: the two score
# columns are the caller's, and everything else is constant and passes the
# rejection rules. `.decide_bounded()` assembles its own context from
# these, so a test reaches the same piece the dispatch reaches.
.b2_decision_scores <- function(left, right) {
  out <- cbind(left, right)
  dimnames(out) <- list(paste0("T", seq_along(left)), c("F1", "F2"))
  out
}

.b2_decide <- function(score, n_cores = 1L) {
  test_ids <- rownames(score)
  family_ids <- colnames(score)
  n <- length(test_ids)
  m <- length(family_ids)
  # Open the run scope a public entry opens, so the returned `n_cores` is the
  # widest dispatch this call actually made, not an earlier test's dispatch or
  # the caller's request. `.decide_bounded()` reaches `.parallel_map_blocks()`
  # with one block per lane.
  saved_workers <- .parallel_scope_begin(n_cores)
  on.exit(.parallel_scope_end(saved_workers), add = TRUE)
  fill <- function(value, type = "double") {
    out <- matrix(
      rep(value, n * m),
      nrow = n,
      ncol = m,
      dimnames = list(test_ids, family_ids)
    )
    storage.mode(out) <- type
    out
  }
  empty_slots <- matrix(0, nrow = n, ncol = 0L)
  result <- .decide_bounded(
    test_ids = test_ids,
    family_ids = family_ids,
    top_k = 2L,
    score_mat = score,
    conditional_score_mat = score,
    effective_mat = fill(60L, "integer"),
    reliability_mat = fill(0.9),
    conflict_mat = fill(0),
    conflict_effective_mat = fill(60L, "integer"),
    mode_table = data.frame(
      family_id = family_ids,
      mode = rep("trio_ref_sib", m),
      n_known_parents = rep(2L, m),
      n_ref_sibs = rep(1L, m),
      stringsAsFactors = FALSE
    ),
    reference_family_table = data.frame(
      family_id = family_ids,
      status = rep("REGISTERED", m),
      equivalence_set = family_ids,
      equivalence_id = family_ids,
      joint_status = rep("none", m),
      joint_support_n = rep(0L, m),
      joint_activated = rep(FALSE, m),
      parent_status = rep("OK", m),
      n_flagged_ref_sibs = rep(0L, m),
      family_identifiable = rep(TRUE, m),
      assignment_ready = rep(TRUE, m),
      stringsAsFactors = FALSE
    ),
    record_log_bf = stats::setNames(rep(0, m), family_ids),
    prior = list(
      enabled = FALSE,
      family_log_odds = stats::setNames(rep(0, m), family_ids)
    ),
    min_effective_markers = 20L,
    tau_known_bf = 0,
    tau_gap_bf = 0,
    max_conflict = 100L,
    backend = "R",
    x_state = list(
      x_ids = character(0),
      n_filled = integer(n),
      slot_candidate = empty_slots,
      slot_score = empty_slots,
      slot_log_bf = empty_slots,
      slot_effective = empty_slots,
      slot_conflict = empty_slots,
      slot_conflict_effective = empty_slots
    ),
    n_cores = n_cores,
    posterior = NULL
  )
  result$n_cores <- .parallel_workers_used()
  result
}

# The lane counts the two bounded-decision tests compare: always two, plus
# whatever this session allows for three and four lanes. `test_lanes()` caps
# both at the same `test_core_limit()`, so the unique vector is the same one
# each test used before the shared helper.
.b2_lane_counts <- function() {
  unique(c(2L, test_lanes(3L), test_lanes(4L))) # nolint: object_usage_linter. # test helper
}

test_that("the bounded decision keeps signed zero, NA, NaN and infinities across lanes", {
  test_socket_library()
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  score <- .b2_decision_scores(
    left = c(1, 0, NaN, NA, Inf, -Inf, 1, -0, 2, 0),
    right = c(2, -0, 1, NA, -Inf, -Inf, 1, 0, 1, 0)
  )
  serial <- .b2_decide(score)
  expect_identical(serial$n_cores, 1L)
  # The fixture's own outcomes first, so the lane comparison is tied to
  # values a reader can check by eye. Row 2 is the +0/-0 pair: the tie falls to
  # the byte order of the family IDs, and both signed zeros reach the row.
  expect_identical(serial$assignment$top1_family[[2L]], "F1")
  expect_identical(serial$assignment$top2_family[[2L]], "F2")
  expect_identical(1 / serial$assignment$top1_score[[2L]], Inf)
  expect_identical(1 / serial$assignment$top2_score[[2L]], -Inf)
  # Row 4 has no supported family at all; row 5 carries both infinities; row 7
  # is an exact tie and row 8 mirrors the signed-zero pair with -0 first.
  expect_identical(serial$topk[[4L]]$family_id, character(0))
  expect_identical(serial$assignment$top1_score[[5L]], Inf)
  expect_identical(serial$assignment$top2_score[[5L]], -Inf)
  expect_identical(serial$assignment$top1_family[[7L]], "F1")
  expect_identical(1 / serial$assignment$top1_score[[8L]], -Inf)
  expect_identical(1 / serial$assignment$top2_score[[8L]], Inf)
  for (n in .b2_lane_counts()) {
    lanes <- .b2_decide(score, n_cores = n)
    expect_true(
      .b2_same(serial$assignment, lanes$assignment),
      info = paste(n, "lanes: assignment")
    )
    expect_identical(serial$topk, lanes$topk)
    # `.parallel_workers_used()` reads the widest dispatch the call actually
    # made, so the lane comparison above is not a second serial run.
    expect_identical(lanes$n_cores, n)
  }
})

test_that("the bounded layout returns identical values at one, two and four lanes", {
  test_socket_library()
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)
  serial <- .b2_assign(scenario, budget, trace = TRUE)
  # The fixture's exact tie: T_X1 is a child of SX x DX, and DX2 carries DX's
  # genotype row, so the SX x DX2 cross ties SX x DX to the last bit. Both
  # scores of the tied pair have to stay equal at every lane count, and the
  # second-ranked family stays the same one.
  tie_row <- match("T_X1", serial$assignment$individual_id)
  expect_identical(
    serial$assignment$top1_score[[tie_row]],
    serial$assignment$top2_score[[tie_row]]
  )
  for (n in .b2_lane_counts()) {
    lanes <- .b2_assign(scenario, budget, n_cores = n, trace = TRUE)
    expect_true(
      .b2_same(serial$assignment, lanes$assignment),
      info = paste(n, "lanes: assignment")
    )
    expect_identical(serial$topk, lanes$topk)
    expect_identical(
      serial$assignment$top2_family[[tie_row]],
      lanes$assignment$top2_family[[tie_row]]
    )
    # The second posterior pass accumulates in the master in block order. Its
    # trace is the order and the coverage of that accumulation, so identical
    # traces mean the dispatch neither moved nor repeated a block.
    expect_identical(attr(serial, "trace"), attr(lanes, "trace"))
    expect_identical(lanes$params$n_cores_requested, n)
    # `params$n_cores` is the widest dispatch the call actually made, not the
    # request, so this is the parallel proof for the comparison above.
    expect_identical(lanes$params$n_cores, n)
  }
})

test_that("the full layout dispatches its blocks without changing a value", {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  # A finite budget gives the full layout several blocks; the route shares the
  # block loop with the bounded layout, so the same dispatch has to return the
  # same values here as well.
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)
  serial <- .b2_assign(scenario, budget, store = TRUE)
  expect_identical(serial$params$x_layout, "full")
  expect_identical(serial$params$n_cores, 1L)
  # Record the process that scores each block, so the comparison below is
  # tied to a dispatch that actually reached the workers rather than to a
  # value that a serial route could also have produced.
  pids_dir <- tempfile("full-lane-pids-")
  dir.create(pids_dir)
  withr::defer(unlink(pids_dir, recursive = TRUE))
  original_piece_fun <- .cross_piece_fun
  testthat::local_mocked_bindings(
    .cross_piece_fun = function(context) {
      piece <- original_piece_fun(context)
      function(task) {
        worker <- as.character(Sys.getpid())
        writeLines(worker, file.path(pids_dir, worker))
        piece(task)
      }
    },
    .package = test_pkg_name()
  )
  lanes <- .b2_assign(scenario, budget, store = TRUE, n_cores = 2L)
  expect_identical(lanes$params$x_layout, "full")
  expect_identical(lanes$params$n_cores_requested, 2L)
  expect_identical(lanes$params$n_cores, 2L)
  workers <- unique(as.integer(list.files(pids_dir)))
  expect_gte(length(workers), 2L)
  expect_false(Sys.getpid() %in% workers)
  # The run record is the one place the lane count may differ: the call and the
  # ref_check embedded in it each record what they were given. Every other field,
  # including the reference check itself, has to match.
  without_lane_record <- function(x) {
    x$params$n_cores <- NULL
    x$params$n_cores_requested <- NULL
    x$reference_check$params$n_cores <- NULL
    x$reference_check$params$n_cores_requested <- NULL
    x
  }
  .b2_expect_same(
    without_lane_record(serial),
    without_lane_record(lanes),
    "full layout, two lanes"
  )
  # The full layout normalizes the posterior on the complete rows, so both
  # columns have to match exactly -- no tolerance on this route.
  for (field in c("top1_posterior", "unknown_posterior")) {
    expect_true(
      .b2_same(serial$assignment[[field]], lanes$assignment[[field]]),
      info = paste("full layout, two lanes:", field)
    )
  }
})

test_that("a block that fails aborts the scan instead of returning a partial result", {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)
  original <- .cross_block_piece
  testthat::local_mocked_bindings(
    .cross_block_piece = function(task, context) {
      if (identical(as.integer(task$block), 2L)) {
        stop("the second block failed on purpose")
      }
      original(task, context)
    },
    .package = test_pkg_name()
  )
  backend <- .parallel_backend()
  uses_fork <- identical(backend, "fork") ||
    (identical(backend, "auto") && .parallel_can_fork())
  if (!uses_fork) {
    # A socket worker loads a fresh namespace and cannot inherit this mock.
    # Exercise the same failure propagation in the calling process instead.
    testthat::local_mocked_bindings(
      .parallel_map = function(index, fun, n_cores, task_sizes = NULL,
                                    wrap = FALSE) {
        lapply(index, .parallel_wrap(fun, wrap))
      },
      .package = test_pkg_name()
    )
  }
  # The error is what proves there is no partial result: the caller never gets
  # an object whose first block was decided and the rest were not.
  expect_error(
    .b2_assign(scenario, budget, n_cores = 2L),
    "the second block failed on purpose"
  )
})

test_that("the scan refuses a second round of workers inside a worker", {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  inside <- function(i) {
    tryCatch(
      .run_cross_blocks(
        genotype = NULL,
        candidates = NULL,
        test_ids = NULL,
        error_rate = NULL,
        population_af = NULL,
        backend = "R",
        n_cores = 2L
      ),
      error = function(e) conditionMessage(e)
    )
  }
  refused <- .parallel_map(1:2, inside, 2L)
  expect_true(all(vapply(
    refused, function(x) grepl("inside an sibswift", x), logical(1)
  )))
})

# Shared PSOCK bootstrap for tests that inspect the package's socket state.
# `test_socket_library()` must already have run in the calling test; this helper
# only sets the two switches and returns the state env. The cluster is released
# at test exit unless `release = FALSE`, which is reserved for the test whose
# subject is release-on-error.
.b2_psock_state <- function(score_backend = TRUE, release = TRUE,
                            env = parent.frame()) {
  switches <- list(sibswift.parallel_backend = "psock")
  if (isTRUE(score_backend)) {
    switches$sibswift.score_backend <- "R"
  }
  withr::local_options(switches, .local_envir = env)
  state <- getFromNamespace(".parallel_state", test_pkg_name()) # nolint: object_usage_linter. # test helper
  if (isTRUE(release)) {
    withr::defer(
      getFromNamespace(".parallel_release_cluster", test_pkg_name())(), # nolint: object_usage_linter. # test helper
      envir = env
    )
  }
  state
}

test_that("the socket context carries only the test rows", {
  test_socket_library()
  lanes <- test_lanes(2L)
  state <- .b2_psock_state(score_backend = FALSE)
  scenario <- .b2_scenario()
  candidates <- .b2_pairs(scenario)
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  n_cand <- nrow(candidates)
  budget <- .b2_budget(
    2L, n_test, n_marker, n_cand = n_cand, posterior = FALSE
  )
  state_bytes <- .cross_state_peak_bytes(
    n_test, 5L, n_cand, n_groups = 0L
  )
  key_before <- state$psock_key
  sizes <- integer(0)
  original <- getFromNamespace(".parallel_map", test_pkg_name())
  testthat::local_mocked_bindings(
    .parallel_map = function(index, fun, n_cores, task_sizes = NULL,
                                  wrap = FALSE) {
      sizes <<- c(sizes, length(index))
      original(index, fun, n_cores, task_sizes, wrap)
    },
    .package = test_pkg_name()
  )
  run <- .run_cross_blocks(
    genotype = scenario$genotype,
    candidates = candidates,
    test_ids = scenario$test_ids,
    error_rate = rep(0.01, n_marker),
    population_af = scenario$population_af,
    backend = "R",
    cross_block_bytes = budget,
    layout = "bounded",
    state_bytes = state_bytes,
    n_cores = lanes
  )
  # One context for the whole block-loop call, however many batches ran: the
  # piece closure is built once and the transport recognises it again.
  expect_identical(state$psock_key, key_before + 1L)
  expected_context <- .cross_worker_context(
    genotype = scenario$genotype,
    test_ids = scenario$test_ids,
    error_rate = rep(0.01, n_marker),
    population_af = scenario$population_af,
    backend_used = "R",
    skip_conflict = FALSE
  )
  clean_piece <- local(.cross_piece_fun(expected_context))
  wire_env <- environment(state$psock_export$fun)
  clean_env <- environment(clean_piece)
  expect_identical(ls(wire_env, all.names = TRUE), ls(clean_env, all.names = TRUE))
  expect_identical(get("context", envir = wire_env), expected_context)
  expect_identical(parent.env(wire_env), parent.env(clean_env))
  context <- get("context", envir = wire_env)
  parent_ids <- unique(c(candidates$sire_id, candidates$dam_id))
  # The shared context carries the test rows and nothing else: every
  # candidate-parent row travels with the block that names it.
  expect_identical(rownames(context$genotype), scenario$test_ids)
  expect_false(any(parent_ids %in% rownames(context$genotype)))
  expect_false(any(
    scenario$ref_sibs$individual_id %in% rownames(context$genotype)
  ))
  expect_lt(nrow(context$genotype), nrow(scenario$genotype))
  expect_identical(context$test_ids, scenario$test_ids)
  expect_null(context$candidates)
  # Bounded collection: every dispatch carries at most one block per lane and
  # every block is dispatched exactly once, in block order.
  expect_true(all(sizes <= lanes))
  expect_true(all(sizes[-length(sizes)] == lanes))
  expect_identical(sum(sizes), nrow(run$blocks))
})

test_that("the block closure carries the context value, not its caller's frame", {
  context <- list(
    genotype = matrix(
      0, 2L, 2L,
      dimnames = list(c("T1", "T2"), c("M1", "M2"))
    ),
    test_ids = c("T1", "T2"),
    error_rate = c(0.001, 0.001),
    population_af = c(M1 = 0.5, M2 = 0.5),
    backend_used = "R",
    skip_conflict = TRUE
  )
  piece <- local({
    # These stand for what the block loop's frame holds in production: the full
    # candidate table, the genotype matrix (as an attribute here), and any other
    # large local. None of them may reach the transport.
    full_candidates <- data.frame(
      proposed_family_id = rep("SENTINEL_FULL_CANDIDATES", 5000L),
      stringsAsFactors = FALSE
    )
    raw_genotype <- matrix(0, 100L, 100L)
    attr(raw_genotype, "sentinel") <- strrep("SENTINEL_GENOTYPE", 5000L)
    caller_sentinel <- strrep("SENTINEL_CALLER_FRAME", 5000L)
    .cross_piece_fun(context)
  })
  # Serialise exactly what the socket transport sends, before anything reads
  # `context` back through the closure. Finding a sentinel means the factory's
  # caller frame travelled with the closure.
  wire <- serialize(piece, connection = NULL)
  expect_identical(
    grepRaw("SENTINEL_FULL_CANDIDATES", wire, fixed = TRUE),
    integer(0)
  )
  expect_identical(
    grepRaw("SENTINEL_GENOTYPE", wire, fixed = TRUE),
    integer(0)
  )
  expect_identical(
    grepRaw("SENTINEL_CALLER_FRAME", wire, fixed = TRUE),
    integer(0)
  )
  # A twin built from the same context in a clean frame serialises to the same
  # bytes: the closure carries the context value and nothing from the frame it
  # was built in. (Comparing whole byte streams rather than sizes keeps the
  # check independent of the source references R keeps for a source tree.)
  clean <- local(.cross_piece_fun(context))
  expect_identical(wire, serialize(clean, connection = NULL))
  expect_identical(get("context", envir = environment(piece)), context)
})

test_that("a worker is sent its block's parent rows, not the candidate catalog", {
  test_socket_library()
  lanes <- test_lanes(2L)
  testthat::skip_if(lanes < 2L, "parallel dispatch is off in this session")
  state <- .b2_psock_state()
  key_before <- state$psock_key
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  # Two parent rows no other candidate column names. Their IDs are the
  # sentinels: finding one in a worker's input means a block was handed a
  # parent it does not use.
  sentinel_ids <- c("SENTINEL_FATHER", "SENTINEL_MOTHER")
  sentinel <- matrix(
    rep(c(0, 2), each = n_marker),
    nrow = 2L,
    dimnames = list(sentinel_ids, colnames(scenario$genotype))
  )
  scenario$genotype <- rbind(scenario$genotype, sentinel)
  candidates <- .b2_pairs(scenario)
  extra <- candidates[1L, , drop = FALSE]
  extra$proposed_family_id <- paste0(
    "VIRTUAL:", sentinel_ids[[1L]], "x", sentinel_ids[[2L]]
  )
  extra$sire_id <- sentinel_ids[[1L]]
  extra$dam_id <- sentinel_ids[[2L]]
  candidates <- rbind(candidates, extra)
  n_cand <- nrow(candidates)
  budget <- .b2_budget(
    1L, n_test, n_marker, n_cand = n_cand, posterior = FALSE
  )
  scan <- .b2_capture_scan(
    list(
      genotype = scenario$genotype,
      candidates = candidates,
      test_ids = scenario$test_ids,
      population_af = scenario$population_af,
      error_rate = rep(0.01, n_marker)
    ),
    budget = budget,
    lanes = lanes
  )
  # A socket-worker test has to prove a socket worker ran: the scan must have
  # exported a new context to a live cluster. Without this, a silent serial
  # fallback would leave the wire checks below looking at a plain task list.
  expect_gt(state$psock_key, key_before)
  expect_gte(state$cluster_size, lanes)
  expect_gte(length(scan$seen), 2L)
  tasks <- unlist(lapply(scan$seen, `[[`, "tasks"), recursive = FALSE)
  expect_identical(length(tasks), n_cand)
  # The function object the socket transport exports carries the shared
  # context and no parent row: the sentinel has to be absent from its bytes.
  wire_fun <- serialize(scan$seen[[1L]]$fun, connection = NULL)
  for (sentinel_id in sentinel_ids) {
    expect_identical(
      grepRaw(sentinel_id, wire_fun, fixed = TRUE),
      integer(0)
    )
  }
  # The first block names an ordinary pair, so its own transport object must
  # not carry the sentinel either.
  wire_first <- serialize(tasks[[1L]], connection = NULL)
  for (sentinel_id in sentinel_ids) {
    expect_identical(
      grepRaw(sentinel_id, wire_first, fixed = TRUE),
      integer(0)
    )
  }
  # Every task carries exactly the parent rows its candidate columns name.
  for (task in tasks) {
    expect_setequal(
      rownames(task$parent_genotype),
      unique(c(task$candidates$sire_id, task$candidates$dam_id))
    )
    expect_identical(colnames(task$parent_genotype), colnames(scenario$genotype))
  }
  # The far block does name the sentinel pair, so the negative control above
  # is about scope, not about losing the rows altogether.
  last_task <- tasks[[length(tasks)]]
  expect_setequal(rownames(last_task$parent_genotype), sentinel_ids)
  context <- get("context", envir = environment(scan$seen[[1L]]$fun))
  expect_identical(rownames(context$genotype), scenario$test_ids)
  expect_false(any(
    c(candidates$sire_id, candidates$dam_id) %in% rownames(context$genotype)
  ))
})

test_that("the per-lane input grows with markers, not with the parent catalog", {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  withr::local_options(sibswift.score_backend = "R")
  lanes <- test_lanes(2L)
  sizes <- function(scan, n_marker, n_lanes = lanes) {
    budget <- .b2_budget(
      1L, length(scan$test_ids), n_marker,
      n_cand = nrow(scan$candidates), posterior = FALSE
    )
    captured <- .b2_capture_scan(scan, budget, n_lanes)
    first <- captured$seen[[1L]]$tasks
    context <- get("context", envir = environment(captured$seen[[1L]]$fun))
    list(
      batch = length(first),
      context = length(serialize(context, connection = NULL)),
      per_task = vapply(
        first,
        function(task) length(serialize(task, connection = NULL)),
        numeric(1L)
      )
    )
  }
  small <- sizes(.b2_minimal_scan(4L, 4L, 150L), 150L)
  large <- sizes(.b2_minimal_scan(8L, 8L, 150L), 150L)
  # Same one-column blocks, same markers, four times the parent catalog: the
  # shared context is unchanged and each task still carries only its pair.
  expect_identical(small$context, large$context)
  expect_identical(max(small$per_task), max(large$per_task))
  # More markers do grow the per-lane input, and the shared test row with it.
  wide <- sizes(.b2_minimal_scan(4L, 4L, 300L), 300L)
  expect_gt(max(wide$per_task), 1.7 * max(small$per_task))
  expect_gt(wide$context, 1.7 * small$context)
  # The batch holds one task per lane, never one per candidate column.
  expect_identical(small$batch, min(lanes, nrow(.b2_minimal_scan(4L, 4L, 150L)$candidates)))
  expect_identical(large$batch, min(lanes, nrow(.b2_minimal_scan(8L, 8L, 150L)$candidates)))
  wider_lanes <- test_lanes(4L)
  if (wider_lanes > lanes) {
    wide_batch <- sizes(
      .b2_minimal_scan(4L, 4L, 150L), 150L,
      n_lanes = wider_lanes
    )
    expect_identical(wide_batch$batch, min(wider_lanes,
      nrow(.b2_minimal_scan(4L, 4L, 150L)$candidates)))
    # One more lane splits the same columns into more tasks; no task grows.
    expect_length(wide_batch$per_task, wider_lanes)
    expect_identical(max(wide_batch$per_task), max(small$per_task))
  }
})

test_that("a batch releases its blocks before the next dispatch", {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  candidates <- .b2_pairs(scenario)
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  n_cand <- nrow(candidates)
  budget <- .b2_budget(
    2L, n_test, n_marker, n_cand = n_cand, posterior = FALSE
  )
  state_bytes <- .cross_state_peak_bytes(
    n_test, 5L, n_cand, n_groups = 0L
  )
  original <- .parallel_map
  seen <- list()
  testthat::local_mocked_bindings(
    .parallel_map = function(index, fun, n_cores, task_sizes = NULL,
                                  wrap = FALSE) {
      # The dispatcher is entered from the block loop's frame; read what is
      # still reachable there before the new batch's results are placed.
      caller <- parent.frame()
      seen[[length(seen) + 1L]] <<- list(
        blocks = vapply(
          index,
          function(task) as.integer(task$block),
          integer(1L)
        ),
        result = if (exists("result", envir = caller, inherits = FALSE)) {
          caller$result
        } else {
          NULL
        },
        pieces = if (exists("pieces", envir = caller, inherits = FALSE)) {
          caller$pieces
        } else {
          NULL
        }
      )
      original(index, fun, n_cores, task_sizes, wrap)
    },
    .package = test_pkg_name()
  )
  run <- .run_cross_blocks(
    genotype = scenario$genotype,
    candidates = candidates,
    test_ids = scenario$test_ids,
    error_rate = rep(0.01, n_marker),
    population_af = scenario$population_af,
    backend = "R",
    cross_block_bytes = budget,
    layout = "bounded",
    state_bytes = state_bytes,
    skip_conflict = TRUE,
    n_cores = 2L
  )
  expect_identical(run$backend_used, "R")
  expect_gte(length(seen), 3L)
  # Every dispatch starts with the previous batch's last consumed block gone:
  # before the fix, `result` still named block 2, 4, 6, ... at dispatch time.
  after_first <- seen[-1L]
  expect_true(all(vapply(
    after_first, function(x) is.null(x$result), logical(1L)
  )))
  expect_true(all(vapply(
    after_first, function(x) is.null(x$pieces), logical(1L)
  )))
  # The dispatches together cover the whole scan once, in block order.
  expect_identical(
    unlist(lapply(seen, `[[`, "blocks"), use.names = FALSE),
    seq_len(nrow(run$blocks))
  )
})

# Fork-only fixture shared by the warning-tag and error-tag tests. It applies
# the same two skips and fork options both tests used, then returns the serial
# block table and a runner that dispatches those blocks at the requested lane
# count. Each test keeps its own sentinel injection and assertions.
.b2_fork_block_fixture <- function(env = parent.frame()) {
  testthat::skip_if(
    .resolve_cores(2L) < 2L,
    "parallel dispatch is off in this session"
  )
  testthat::skip_if_not(
    .parallel_can_fork(),
    "the fork backend is unavailable, so the worker mock cannot be tested"
  )
  withr::local_options(
    list(
      sibswift.score_backend = "R",
      sibswift.parallel_backend = "fork"
    ),
    .local_envir = env
  )
  scenario <- .b2_scenario()
  candidates <- .b2_pairs(scenario)
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  n_cand <- nrow(candidates)
  budget <- .b2_budget(
    2L, n_test, n_marker, n_cand = n_cand, posterior = FALSE
  )
  state_bytes <- .cross_state_peak_bytes(
    n_test, 5L, n_cand, n_groups = 0L
  )
  run <- function(n_cores) {
    .run_cross_blocks(
      genotype = scenario$genotype,
      candidates = candidates,
      test_ids = scenario$test_ids,
      error_rate = rep(0.01, n_marker),
      population_af = scenario$population_af,
      backend = "R",
      cross_block_bytes = budget,
      layout = "bounded",
      state_bytes = state_bytes,
      skip_conflict = TRUE,
      n_cores = n_cores
    )
  }
  list(run = run, blocks = run(1L)$blocks)
}

test_that("warnings name the global candidate block across batches", {
  fixture <- .b2_fork_block_fixture()
  run <- fixture$run
  blocks <- fixture$blocks
  expect_gte(nrow(blocks), 3L)
  # Blocks 1 and 3 fall in different batches and at the same position in each:
  # their batch-local task tags are both 1.
  warn_ids <- blocks$first_family_id[c(1L, 3L)]
  original <- .cross_parents
  testthat::local_mocked_bindings(
    .cross_parents = function(candidates, genotype) {
      family <- as.character(candidates$proposed_family_id[[1L]])
      if (family %in% warn_ids) {
        warning("sentinel warning from ", family)
      }
      original(candidates, genotype)
    },
    .package = test_pkg_name()
  )
  captured <- list()
  withCallingHandlers(
    run(2L),
    warning = function(w) {
      captured[[length(captured) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  sentinel <- Filter(
    function(w) grepl("sentinel warning", conditionMessage(w)),
    captured
  )
  expect_length(sentinel, 2L)
  expect_identical(
    vapply(sentinel, function(w) attr(w, "sibswift_block"), integer(1L)),
    c(1L, 3L)
  )
  # The batch-local task position is not the block number.
  expect_identical(
    vapply(sentinel, function(w) attr(w, "sibswift_task"), integer(1L)),
    c(1L, 1L)
  )
  expect_identical(
    vapply(
      sentinel,
      function(w) attr(w, "sibswift_block_first_column"),
      integer(1L)
    ),
    blocks$first_column[c(1L, 3L)]
  )
  expect_identical(
    vapply(
      sentinel,
      function(w) attr(w, "sibswift_block_last_column"),
      integer(1L)
    ),
    blocks$last_column[c(1L, 3L)]
  )
})

test_that("a failing block names its global number and candidate columns", {
  fixture <- .b2_fork_block_fixture()
  run <- fixture$run
  blocks <- fixture$blocks
  fail_id <- blocks$first_family_id[[3L]]
  original <- .cross_parents
  testthat::local_mocked_bindings(
    .cross_parents = function(candidates, genotype) {
      if (identical(
        as.character(candidates$proposed_family_id[[1L]]),
        fail_id
      )) {
        stop("sentinel failure from block 3")
      }
      original(candidates, genotype)
    },
    .package = test_pkg_name()
  )
  message <- tryCatch(
    run(2L),
    error = function(e) conditionMessage(e)
  )
  expect_match(message, "sentinel failure from block 3", fixed = TRUE)
  # The dispatch's own position restarts at 1 in the second batch; the tag
  # names the block in the whole scan and the columns it was handed.
  expect_match(
    message,
    sprintf(
      "candidate block 3, candidate columns %d-%d",
      blocks$first_column[[3L]],
      blocks$last_column[[3L]]
    ),
    fixed = TRUE
  )
})

test_that("the socket backend decides the bounded layout like the serial route", {
  test_socket_library()
  lanes <- test_lanes(2L)
  testthat::skip_if(lanes < 2L, "parallel dispatch is off in this session")
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)
  withr::local_options(sibswift.parallel_backend = "serial")
  serial <- .b2_assign(scenario, budget)
  withr::local_options(sibswift.parallel_backend = "psock")
  sock <- .b2_assign(scenario, budget, n_cores = lanes)
  # `params$n_cores` is the widest dispatch the call actually made, not the
  # request, so this also proves the PSOCK route dispatched its workers.
  expect_identical(sock$params$n_cores, lanes)
  expect_identical(sock$params$n_cores_requested, lanes)
  expect_true(.b2_same(serial$assignment, sock$assignment))
  expect_identical(serial$topk, sock$topk)
})

test_that("the X candidate-block axis counts in the top-level socket budget", {
  test_socket_library()
  lanes <- test_lanes(5L)
  state <- .b2_psock_state()
  scenario <- .b2_scenario()
  n_marker <- ncol(scenario$genotype)
  candidates <- .b2_catalog(scenario)
  # The bound counts the sire and dam records the scan can pair, before the
  # ref_check removes anything: five sires and six dams.
  entries <- lapply(seq_len(nrow(scenario$parents)), function(i) {
    sire <- scenario$parents$sire_id[[i]]
    dam <- scenario$parents$dam_id[[i]]
    list(
      sire_id = sire,
      dam_id = dam,
      sire_geno = scenario$genotype[sire, ],
      dam_geno = scenario$genotype[dam, ]
    )
  })
  expect_identical(.cross_scan_axis(candidates, entries), 30L)
  expect_identical(.cross_scan_axis(NULL, list()), 0L)
  # A zero-row catalog still runs the scan (the setup only turns off on
  # `NULL`), and the scan then pairs registered parents alone: the bound
  # must not fall back to 0 just because the catalog has no rows.
  empty_catalog <- structure(
    data.frame(
      parent_id = character(), role = character(),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = matrix(
      numeric(), nrow = 0L, ncol = n_marker,
      dimnames = list(character(), colnames(scenario$genotype))
    )
  )
  expect_identical(
    .cross_scan_axis(empty_catalog, entries),
    as.integer(
      length(unique(vapply(entries, `[[`, character(1), "sire_id"))) *
        length(unique(vapply(entries, `[[`, character(1), "dam_id")))
    )
  )
  n_cand <- nrow(.b2_pairs(scenario))
  # One registered family each for F1, F2, and one test: the early axes are
  # one test, two families and two reference siblings, all narrower than the request. The
  # X scan then has 28 one-column blocks.
  budget <- .b2_budget(
    1L, 1L, n_marker, n_cand = n_cand, posterior = FALSE
  )
  original_begin <- .parallel_scope_begin
  bounds <- numeric()
  testthat::local_mocked_bindings(
    .parallel_scope_begin = function(n_cores = 1L, axis_bound = Inf) {
      bounds <<- c(bounds, axis_bound)
      original_begin(n_cores, axis_bound)
    },
    .package = test_pkg_name()
  )
  original_absorb <- .cross_state_absorb
  cluster_sizes <- integer()
  testthat::local_mocked_bindings(
    .cross_state_absorb = function(...) {
      cluster_sizes <<- c(cluster_sizes, state$cluster_size)
      original_absorb(...)
    },
    .package = test_pkg_name()
  )
  result <- withr::with_options(
    list(sibswift.cross_block_bytes = budget),
    suppressMessages(assign_families(
      scenario$genotype,
      parents = scenario$parents,
      ref_sibs = scenario$ref_sibs,
      test_ids = "T_F1",
      candidate_parents = candidates,
      population_af = scenario$population_af,
      error_rate = rep(0.01, n_marker),
      backend = "R",
      n_cores = lanes
    ))
  )
  expect_identical(result$params$n_mating_candidates_examined, n_cand)
  # The budget the entry hands the scope covers the later X block axis, not
  # only the narrow stages that dispatch first.
  expect_gte(max(bounds), n_cand)
  expect_identical(result$params$n_cores_requested, lanes)
  expect_identical(result$params$n_cores, lanes)
  expect_true(any(cluster_sizes >= lanes))
})

test_that("an error raised while absorbing a block releases the socket cluster", {
  test_socket_library()
  lanes <- test_lanes(2L)
  testthat::skip_if(lanes < 2L, "parallel dispatch is off in this session")
  state <- .b2_psock_state(release = FALSE)
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE)
  n_cand <- full$params$n_mating_candidates_examined
  budget <- .b2_budget(2L, n_test, n_marker, n_cand = n_cand)
  # The callback runs in the master, after a batch has come back from the
  # workers: this is the error the call cannot see coming before it dispatches.
  testthat::local_mocked_bindings(
    .cross_state_absorb = function(...) {
      stop("the absorbed block failed on purpose")
    },
    .package = test_pkg_name()
  )
  expect_error(
    .b2_assign(scenario, budget, n_cores = lanes),
    "the absorbed block failed on purpose"
  )
  expect_null(state$cluster)
  expect_identical(state$cluster_size, 0L)
})

test_that("the compiled backend matches the full layout across prior blocks", {
  testthat::skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()) &&
      is.loaded("topk_cpp", PACKAGE = test_pkg_name()),
    "compiled kernels unavailable"
  )
  withr::local_options(sibswift.score_backend = "cpp")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  full <- .b2_assign(scenario, Inf, store = TRUE, backend = "cpp")
  n_cand <- full$params$n_mating_candidates_examined
  registered <- colnames(full$score_matrix)
  registered <- registered[!grepl("^VIRTUAL:", registered)]
  x_ids <- grep("^VIRTUAL:", colnames(full$score_matrix), value = TRUE)
  for (columns in c(1L, 2L, 3L)) {
    budget <- .b2_budget(
      columns, n_test, n_marker,
      n_cand = n_cand, backend = "cpp"
    )
    bounded <- .b2_assign(
      scenario, budget, backend = "cpp", trace = TRUE
    )
    .b2_expect_blocks(bounded, n_cand, columns)
    .b2_expect_same(full, bounded, paste("cpp bounded width", columns))
    expect_true(.b2_trace_ok(
      attr(bounded, "trace"), registered, x_ids,
      block_widths = bounded$params$cross_blocks$n_columns
    ))
  }
})

test_that("the zero-error run keeps impossible and missing rows distinct", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  n_test <- length(scenario$test_ids)
  n_marker <- ncol(scenario$genotype)
  rate <- rep(0, n_marker)
  full <- .b2_assign(scenario, Inf, store = TRUE, priors = FALSE,
                     error_rate = rate)
  n_cand <- full$params$n_mating_candidates_examined
  bounded <- .b2_assign(
    scenario,
    .b2_budget(2L, n_test, n_marker, n_cand = n_cand, posterior = FALSE),
    priors = FALSE,
    error_rate = rate
  )
  # With no priors both posterior columns are NA, and the whole assignment
  # must match exactly, tolerance included.
  expect_true(.b2_same(full$assignment, bounded$assignment))
  expect_true(all(is.na(full$assignment$top1_posterior)))
  expect_true(.b2_same(full$topk, bounded$topk))
  expect_true(.b2_same(
    full$new_mating_candidates, bounded$new_mating_candidates
  ))

  impossible <- full$topk[["T_IMPOSSIBLE"]]
  expect_identical(nrow(impossible), 5L)
  expect_true(all(!is.finite(impossible$score)))
  expect_identical(nrow(full$topk[["T_MISS"]]), 0L)
  expect_true(all(!is.finite(full$topk[["T_MIX"]]$score)))
  # The all-NA and all-`-Inf` rows share one bounded state; NA must not be
  # read as `-Inf` there.
  missing_row <- full$assignment$individual_id == "T_MISS"
  impossible_row <- full$assignment$individual_id == "T_IMPOSSIBLE"
  expect_true(all(is.na(full$assignment$top1_score[missing_row])))
  expect_true(all(is.finite(full$assignment$top1_score[impossible_row]) |
                    full$assignment$top1_score[impossible_row] == -Inf))
})

test_that("the two second-place rules read different competitor sets", {
  withr::local_options(sibswift.score_backend = "R")
  # The novel dam DX differs from D1 at 12 markers, so F3 = SX x D1 scores
  # between the X winner SX x DX and the X runner-up S1 x DX. The X-set
  # second place is therefore S1 x DX, while the global distinct second place
  # is the registered family F3. PairGap must use the first and RegisteredGap
  # the second (design section 4.6.4.4).
  set.seed(20261021)
  n_marker <- 120L
  marker_ids <- paste0("M", seq_len(n_marker))
  sx <- stats::rbinom(n_marker, 2L, 0.5)
  d1 <- stats::rbinom(n_marker, 2L, 0.5)
  dx <- d1
  flips <- sample.int(n_marker, 12L)
  dx[flips] <- 2 - dx[flips]
  parent_geno <- rbind(S1 = 2 - sx, SX = sx, D1 = d1, DX = dx)
  colnames(parent_geno) <- marker_ids
  genotype <- rbind(
    parent_geno,
    T_X = .b2_child(parent_geno["SX", ], parent_geno["DX", ]),
    T_F1 = .b2_child(parent_geno["S1", ], parent_geno["D1", ]),
    A1 = .b2_child(parent_geno["S1", ], parent_geno["D1", ]),
    A3 = .b2_child(parent_geno["SX", ], parent_geno["D1", ])
  )
  storage.mode(genotype) <- "numeric"
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("S1", "SX", "D1", "DX"),
      role = c("SIRE", "SIRE", "DAM", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  run <- function(store, budget = Inf) {
    withr::with_options(list(sibswift.cross_block_bytes = budget), {
      suppressMessages(assign_families(genotype, parents = data.frame(family_id = c("F1", "F3"),
                       sire_id = c("S1", "SX"), dam_id = c("D1", "D1"), stringsAsFactors = FALSE),
                       ref_sibs = data.frame(individual_id = c("A1", "A3"), family_id = c("F1", "F3"),
                       stringsAsFactors = FALSE), test_ids = c("T_X", "T_F1"), candidate_parents = candidates,
                       population_af = rep(0.5, n_marker), error_rate = rep(0.01, n_marker), backend = "R",
                       control = list(min_effective_markers = 20L, store_full_matrices = store)))
    })
  }
  full <- run(TRUE)
  expect_identical(full$params$n_mating_candidates_examined, 2L)
  row <- full$assignment[full$assignment$individual_id == "T_X", ]
  x_ids <- grep("^VIRTUAL", colnames(full$score_matrix), value = TRUE)
  x_scores <- full$score_matrix["T_X", x_ids]
  x_top <- max(x_scores)
  x_second <- sort(x_scores, decreasing = TRUE)[[2L]]
  registered_scores <- full$score_matrix["T_X", c("F1", "F3")]
  registered_top <- max(registered_scores)

  expect_identical(unname(row$top1_family), names(which.max(x_scores)))
  expect_gt(registered_top, x_second)
  expect_lt(registered_top, x_top)
  expect_equal(unname(row$pair_gap_log_bf), unname(x_top - x_second))
  expect_equal(
    unname(row$registered_gap_log_bf),
    unname(x_top - registered_top)
  )

  bounded <- run(FALSE, 1e9)
  expect_identical(bounded$params$x_layout, "bounded")
  expect_true(.b2_same(full$assignment, bounded$assignment))
})

test_that("a single candidate, an empty candidate set and non-ASCII IDs run", {
  withr::local_options(sibswift.score_backend = "R")
  set.seed(11)
  n_marker <- 120L
  marker_ids <- paste0("M", seq_len(n_marker))
  parent_geno <- matrix(
    stats::rbinom(3L * n_marker, 2L, 0.5),
    nrow = 3L,
    dimnames = list(c("S1", "SX", "D1"), marker_ids)
  )
  genotype <- rbind(
    parent_geno,
    T1 = .b2_child(parent_geno["S1", ], parent_geno["D1", ]),
    TX = .b2_child(parent_geno["SX", ], parent_geno["D1", ]),
    A1 = .b2_child(parent_geno["S1", ], parent_geno["D1", ])
  )
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = "F1", sire_id = "S1", dam_id = "D1",
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = "A1", family_id = "F1", stringsAsFactors = FALSE
  )
  run <- function(catalog, store, budget = Inf) {
    withr::with_options(list(sibswift.cross_block_bytes = budget), {
      suppressMessages(assign_families(genotype, parents = parents, ref_sibs = ref_sibs, test_ids = c(
                         "T1", "TX"), candidate_parents = catalog, population_af = rep(0.5, n_marker),
                       error_rate = rep(0.01, n_marker), backend = "R", control = list(
                         min_effective_markers = 20L, store_full_matrices = store)))
    })
  }

  one <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("SX", "D1"), role = c("SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  one_full <- run(one, TRUE)
  one_bounded <- run(one, FALSE, 1e9)
  expect_identical(one_full$params$n_mating_candidates_examined, 1L)
  expect_identical(one_bounded$params$x_layout, "bounded")
  expect_true(.b2_same(one_full$assignment, one_bounded$assignment))
  # With one candidate there is no X second place.
  expect_true(is.infinite(
    one_full$assignment$pair_gap_log_bf[
      one_full$assignment$individual_id == "TX"
    ]
  ))

  empty <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("S1", "D1"), role = c("SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  empty_run <- run(empty, FALSE)
  expect_identical(empty_run$params$x_layout, "none")
  expect_identical(empty_run$params$n_mating_candidates_examined, 0L)
  expect_false(any(grepl("^VIRTUAL:", colnames(empty_run$score_matrix))))

  ids_sire <- c("SIRE_A", "SIRE_B")
  ids_dam <- c("DAM_A", "DAM_B")
  parent_ids <- c(ids_sire, ids_dam)
  set.seed(31)
  wide <- matrix(
    stats::rbinom(length(parent_ids) * n_marker, 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  wide_genotype <- rbind(
    wide,
    OFFSPRING_A = .b2_child(wide["SIRE_A", ], wide["DAM_A", ]),
    OFFSPRING_B = .b2_child(wide["SIRE_B", ], wide["DAM_B", ]),
    REF_SIB_A = .b2_child(wide["SIRE_A", ], wide["DAM_A", ])
  )
  storage.mode(wide_genotype) <- "numeric"
  wide_candidates <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = parent_ids,
      role = rep(c("SIRE", "DAM"), each = 2L),
      stringsAsFactors = FALSE
    ),
    genotype = wide_genotype
  )
  wide_run <- function(store) {
    suppressMessages(assign_families(wide_genotype, parents = data.frame(family_id = "FAMILY_A",
                       sire_id = "SIRE_A", dam_id = "DAM_A", stringsAsFactors = FALSE), ref_sibs = data.frame(
                       individual_id = "REF_SIB_A", family_id = "FAMILY_A", stringsAsFactors = FALSE),
                     test_ids = c("OFFSPRING_A", "OFFSPRING_B"), candidate_parents = wide_candidates,
                     population_af = rep(0.5, n_marker), error_rate = rep(0.01, n_marker), backend = "R",
                     control = list(min_effective_markers = 20L, store_full_matrices = store)))
  }
  wide_full <- wide_run(TRUE)
  wide_bounded <- wide_run(FALSE)
  expect_identical(wide_bounded$params$x_layout, "bounded")
  expect_true(.b2_same(wide_full$assignment, wide_bounded$assignment))
  expect_true(.b2_same(wide_full$topk, wide_bounded$topk))
})

test_that("the latent fixture keeps the latent alternative and shared-parent group exact", {
  withr::local_options(sibswift.score_backend = "R")
  # A 0P family whose true dam is known (D_TRUE) beside two novel sires: one
  # LATENT node and one shared-parent group (dam D_TRUE) that contains the
  # latent node and the two X candidates pairing a novel sire with D_TRUE.
  set.seed(7)
  n_marker <- 200L
  marker_ids <- paste0("M", seq_len(n_marker))
  allele_frequency <- stats::runif(n_marker, 0.3, 0.7)
  names(allele_frequency) <- marker_ids
  founder_ids <- c(
    "D_TRUE", "U_S0", "U1", "U3", "U2", "U4",
    "D_DECOY1", "D_DECOY2", "D_DECOY3"
  )
  founders <- matrix(
    stats::rbinom(length(founder_ids) * n_marker, 2L, allele_frequency),
    nrow = length(founder_ids),
    dimnames = list(founder_ids, marker_ids)
  )
  latent_child <- function(sire, dam, n, prefix) {
    out <- t(vapply(seq_len(n), function(index) {
      .b2_child(sire, dam)
    }, numeric(n_marker)))
    rownames(out) <- paste0(prefix, seq_len(n))
    colnames(out) <- marker_ids
    out
  }
  genotype <- rbind(
    founders[c("D_TRUE", "D_DECOY1", "D_DECOY2", "D_DECOY3", "U2", "U4"), ],
    latent_child(founders["U_S0", ], founders["D_TRUE", ], 3L, "A_F0_"),
    latent_child(founders["U_S0", ], founders["D_TRUE", ], 3L, "T_F0_"),
    latent_child(founders["U1", ], founders["D_TRUE", ], 3L, "A_F1_"),
    latent_child(founders["U1", ], founders["D_TRUE", ], 3L, "T_F1_"),
    latent_child(founders["U3", ], founders["D_TRUE", ], 3L, "POLL_")
  )
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F0", "F1"),
    sire_id = c(NA_character_, NA_character_),
    dam_id = c(NA_character_, "D_TRUE"),
    stringsAsFactors = FALSE
  )
  ref_sibs <- rbind(
    data.frame(individual_id = paste0("A_F0_", 1:3), family_id = "F0",
               weight = 1),
    data.frame(individual_id = paste0("A_F1_", 1:3), family_id = "F1",
               weight = 1)
  )
  test_ids <- c(
    paste0("T_F0_", 1:3), paste0("T_F1_", 1:3), paste0("POLL_", 1:3)
  )
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("D_TRUE", "D_DECOY1", "D_DECOY2", "D_DECOY3", "U2", "U4"),
      role = c(rep("DAM", 4L), rep("SIRE", 2L)),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  n_test <- length(test_ids)
  run <- function(store, budget = Inf, trace = FALSE) {
    env <- if (trace) new.env(parent = emptyenv()) else NULL
    if (!is.null(env)) {
      env$columns <- list()
    }
    out <- withr::with_options(
      list(sibswift.cross_block_bytes = budget, sibswift.cross_posterior_trace = env),
      suppressMessages(assign_families(genotype, parents = parents, ref_sibs = ref_sibs, test_ids = test_ids,
                         candidate_parents = candidates, population_af = allele_frequency, error_rate = 0.05,
                         mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE),
                         family_prior = c(F0 = 0.45, F1 = 0.45), unknown_prior = 0.1, top_k = 5L,
                         backend = "R", control = list(ref_sib_contamination = 0.05,
                           min_effective_markers = 20L, store_full_matrices = store)))
    )
    if (!is.null(env)) {
      attr(out, "trace") <- env$columns
    }
    out
  }
  full <- run(TRUE)
  expect_identical(full$params$n_latent_parent_nodes, 1L)
  n_cand <- full$params$n_mating_candidates_examined
  expect_identical(n_cand, 8L)
  expect_true("LATENT:F0" %in% colnames(full$score_matrix))
  latent_winners <- full$assignment$top1_family[
    grepl("^T_F0_", full$assignment$individual_id)
  ]
  expect_true(all(latent_winners == "LATENT:F0"))
  f1_winners <- full$assignment$top1_family[
    grepl("^T_F1_", full$assignment$individual_id)
  ]
  expect_true(all(f1_winners == "F1"))
  expect_true(any(grepl(
    "shared_dam=D_TRUE",
    full$assignment$shared_parent_annotation,
    fixed = TRUE
  )))
  expect_identical(nrow(full$params$cross_blocks), 1L)

  n_groups <- 1L
  for (columns in c(1L, 2L, 3L, 100L)) {
    budget <- .b2_budget(
      columns, n_test, n_marker,
      n_cand = n_cand, n_groups = n_groups
    )
    bounded <- run(FALSE, budget)
    label <- paste("latent bounded width", columns)
    expect_identical(bounded$params$x_layout, "bounded")
    .b2_expect_blocks(bounded, n_cand, min(columns, n_cand))
    .b2_expect_same(full, bounded, label)
  }

  traced <- run(
    FALSE,
    .b2_budget(2L, n_test, n_marker, n_cand = n_cand, n_groups = n_groups),
    trace = TRUE
  )
  trace <- attr(traced, "trace")
  expect_true(.b2_trace_ok(
    trace,
    registered = c("F0", "F1"),
    x_ids = grep("^VIRTUAL:", colnames(full$score_matrix), value = TRUE),
    trailing = "LATENT:F0",
    block_widths = traced$params$cross_blocks$n_columns
  ))
})

test_that("the provisional scan is exact across block widths in both layouts", {
  withr::local_options(sibswift.score_backend = "R")
  scenario <- .b2_scenario()
  candidates <- .b2_pairs(scenario)
  n_cand <- nrow(candidates)
  expect_identical(n_cand, 28L)
  requests <- list(
    list(family_id = "F_PROV1", ref_sib_id = "T_X1"),
    list(family_id = "F_PROV2", ref_sib_id = "T_MISS"),
    list(family_id = "F_PROV3", ref_sib_id = "T_IMPOSSIBLE")
  )
  # Zero error makes the first five homozygous markers decisive: T_X1 ties
  # exactly between the two identical-dam pairs, T_MISS is all-NA and
  # T_IMPOSSIBLE is all-`-Inf`.
  rate <- rep(0, ncol(scenario$genotype))
  scan <- function(budget, bounded) {
    .provisional_scan_pairs(
      genotype = scenario$genotype,
      candidates = candidates,
      scan_requests = requests,
      error_rate = rate,
      population_af = scenario$population_af,
      backend = "R",
      cross_block_bytes = budget,
      bounded = bounded
    )
  }
  full <- scan(Inf, FALSE)
  bounded_full <- scan(Inf, TRUE)
  expect_true(.b2_same(full$pairs, bounded_full$pairs))
  # The reference sibling T_X1 ties exactly between SXxDX and SXxDX2.
  expect_identical(full$pairs[[1L]]$sire_id, "SX")
  expect_identical(full$pairs[[1L]]$dam_id, "DX")
  expect_identical(full$pairs[[1L]]$best_vs_second_log_bf, 0)
  # The all-NA reference sibling has no candidate at all; the all-`-Inf` reference sibling keeps
  # the first column and a `NaN` gap, exactly as the matrix path does.
  expect_null(full$pairs[[2L]])
  expect_true(is.nan(full$pairs[[3L]]$best_vs_second_log_bf))

  for (columns in c(1L, 2L, 3L)) {
    budget <- .b2_budget(
      columns, length(scenario$test_ids), ncol(scenario$genotype),
      n_cand = n_cand, posterior = FALSE
    )
    blocked <- scan(budget, TRUE)
    expect_true(
      .b2_same(full$pairs, blocked$pairs),
      info = paste("provisional pairs at width", columns)
    )
    expect_identical(
      nrow(blocked$blocks),
      as.integer(ceiling(n_cand / columns))
    )
  }

  # The single-reference-sibling wrapper, bounded against whole-column.
  mode_table <- data.frame(
    family_id = c("F_PROV1", "F_PROV2", "F_PROV3"),
    n_ref_sibs = c(1L, 1L, 1L),
    n_known_parents = c(0L, 0L, 0L),
    stringsAsFactors = FALSE
  )
  scoring_ref_sibs <- data.frame(
    individual_id = c("T_X1", "T_MISS", "T_IMPOSSIBLE"),
    family_id = c("F_PROV1", "F_PROV2", "F_PROV3"),
    stringsAsFactors = FALSE
  )
  pairs <- function(bounded, budget) {
    .provisional_parent_pairs(
      genotype = scenario$genotype,
      mode_table = mode_table,
      scoring_ref_sibs = scoring_ref_sibs,
      reference_check = NULL,
      candidates = candidates,
      error_rate = rate,
      population_af = scenario$population_af,
      backend = "R",
      multiplicity_correction = "log_n",
      cross_block_bytes = budget,
      bounded = bounded
    )
  }
  wide <- pairs(FALSE, Inf)
  narrow <- pairs(
    TRUE,
    .b2_budget(2L, length(scenario$test_ids), ncol(scenario$genotype),
               n_cand = n_cand, posterior = FALSE)
  )
  expect_true(.b2_same(wide$pairs, narrow$pairs))
  expect_identical(wide$pairs$family_id, c("F_PROV1", "F_PROV3"))
  expect_identical(wide$pairs$source, c("cross_scan", "cross_scan"))
})

test_that("shared-parent groups are built from role and parent ID", {
  predictive <- list(
    resolution_parent_id = c(F1 = "P", F2 = "P", F3 = "Q", G1 = "R", H1 = "D1"),
    resolution_role = c(F1 = "sire", F2 = "sire", F3 = "sire", G1 = "sire",
                        H1 = "dam")
  )
  candidates <- data.frame(
    proposed_family_id = c("X1", "X2", "X3", "X4"),
    sire_id = c("P", "P", "Q", "Z"),
    dam_id = c("D1", "D2", "D3", "D1"),
    stringsAsFactors = FALSE
  )
  groups <- .cross_resolution_groups(
    predictive = predictive,
    candidates = candidates,
    reference_check = NULL,
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  )
  expect_identical(length(groups), 3L)
  expect_identical(groups[[1L]]$role, "sire")
  expect_identical(groups[[1L]]$parent_id, "P")
  expect_identical(groups[[1L]]$x_index, c(1L, 2L))
  expect_identical(groups[[2L]]$parent_id, "Q")
  expect_identical(groups[[2L]]$x_index, 3L)
  # R has no X member and is dropped; the dam group matches the dam ID.
  expect_identical(groups[[3L]]$role, "dam")
  expect_identical(groups[[3L]]$parent_id, "D1")
  expect_identical(groups[[3L]]$x_index, c(1L, 4L))

  state <- .cross_state_new(
    test_ids = c("t1", "t2"),
    x_ids = candidates$proposed_family_id,
    top_k = 2L,
    groups = groups
  )
  expect_identical(.cross_group_position(state, "sire", "P"), 1L)
  expect_identical(.cross_group_position(state, "dam", "D1"), 3L)
  expect_true(is.na(.cross_group_position(state, "sire", "R")))
})

test_that("the bounded resolution gap matches the full competitor set", {
  # The pipeline builds `rows` with `match()` against the predictive matrix
  # row names, so these are positions; the per-test group vectors are indexed
  # the same way.
  rows <- seq_len(2L)
  registered <- c("F1", "F2", "F3")
  x_ids <- c("VIRTUAL:X1", "VIRTUAL:X2", "VIRTUAL:X3", "VIRTUAL:X4")
  all_ids <- c(registered, x_ids)
  set.seed(5)
  full_sib <- matrix(
    stats::rnorm(length(rows) * length(all_ids), 0, 10),
    nrow = length(rows),
    dimnames = list(rows, all_ids)
  )
  paternal <- matrix(
    stats::rnorm(length(rows) * length(all_ids), 0, 10),
    nrow = length(rows),
    dimnames = list(rows, all_ids)
  )
  maternal <- matrix(
    stats::rnorm(length(rows) * length(all_ids), 0, 10),
    nrow = length(rows),
    dimnames = list(rows, all_ids)
  )
  sire_id <- c(F1 = "P", F2 = "P", F3 = "Q", F4 = "R",
               stats::setNames(c("P", "P", "Q", "Z"), x_ids))
  dam_id <- c(F1 = "D1", F2 = "D2", F3 = "D3", F4 = "D4",
              stats::setNames(c("D1", "D2", "D3", "D1"), x_ids))
  context_full <- list(
    parent_id = c(F1 = "P", F2 = "P", F3 = "Q", F4 = "R"),
    role = c(F1 = "sire", F2 = "sire", F3 = "sire", F4 = "sire"),
    sire_id = sire_id[paste0("F", 1:4)],
    dam_id = dam_id[paste0("F", 1:4)]
  )
  # The full layout sees X competitors as extra columns and extra context.
  context_full$sire_id <- c(
    context_full$sire_id,
    stats::setNames(c("P", "P", "Q", "Z"), x_ids)
  )
  context_full$dam_id <- c(
    context_full$dam_id,
    stats::setNames(c("D1", "D2", "D3", "D1"), x_ids)
  )
  full_predictive <- list(
    predictive_loglik_matrix = full_sib,
    paternal_half_sib_loglik_matrix = paternal,
    maternal_half_sib_loglik_matrix = maternal
  )
  bounded_predictive <- list(
    predictive_loglik_matrix = full_sib[, registered, drop = FALSE],
    paternal_half_sib_loglik_matrix = paternal[, registered, drop = FALSE],
    maternal_half_sib_loglik_matrix = maternal[, registered, drop = FALSE]
  )

  candidates <- data.frame(
    proposed_family_id = x_ids,
    sire_id = c("P", "P", "Q", "Z"),
    dam_id = c("D1", "D2", "D3", "D1"),
    stringsAsFactors = FALSE
  )
  groups <- .cross_resolution_groups(
    predictive = list(
      resolution_parent_id = c(F1 = "P", F2 = "P", F3 = "Q"),
      resolution_role = c(F1 = "sire", F2 = "sire", F3 = "sire")
    ),
    candidates = candidates,
    reference_check = NULL,
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  )
  state <- .cross_state_new(
    test_ids = rows, x_ids = x_ids, top_k = 2L, groups = groups
  )
  scored <- list(
    loglik = full_sib[, x_ids, drop = FALSE],
    log_bf = full_sib[, x_ids, drop = FALSE],
    effective = matrix(10L, nrow = length(rows), ncol = length(x_ids),
                       dimnames = list(rows, x_ids)),
    relationship_effective = matrix(10L, nrow = length(rows),
                                    ncol = length(x_ids),
                                    dimnames = list(rows, x_ids)),
    conflict = matrix(0, nrow = length(rows), ncol = length(x_ids),
                      dimnames = list(rows, x_ids)),
    conflict_effective = matrix(10L, nrow = length(rows),
                                ncol = length(x_ids),
                                dimnames = list(rows, x_ids)),
    paternal_half_sib_loglik = paternal[, x_ids, drop = FALSE],
    maternal_half_sib_loglik = maternal[, x_ids, drop = FALSE]
  )
  state <- .cross_state_absorb(state, seq_along(x_ids), x_ids, scored)

  expected <- .resolution_gap("F1", rows, full_predictive, context_full)
  actual <- .resolution_gap_bounded(
    "F1", rows, bounded_predictive, context_full, state
  )
  expect_identical(actual$gap, expected$gap)
  expect_identical(actual$argmax_member, expected$argmax_member)
  expect_identical(actual$argmax_hypothesis, expected$argmax_hypothesis)
  expect_identical(actual$members, expected$members)

  # A shared-parent X candidate without a group state must abort rather than
  # return a partial competitor set.
  no_group <- .cross_state_new(
    test_ids = rows, x_ids = x_ids, top_k = 2L, groups = NULL
  )
  expect_error(
    .resolution_gap_bounded(
      "F1", rows, bounded_predictive, context_full, no_group
    ),
    "no bounded resolution group"
  )
})

test_that("a finite near tie keeps the exact side of the resolution threshold", {
  # Design section 4.6.4.7A: inside one shared-parent group two X candidates
  # differ by 5e-11. The exact larger value must win; a tolerance-based tie
  # break would keep the earlier, lower column and move the gap across
  # `tau_resolution_bf`. The two rows put the exact gap on either side of the
  # threshold, so both classifications are exercised.
  rows <- seq_len(2L)
  registered <- c("F1", "F2")
  x_ids <- c("VIRTUAL:X1", "VIRTUAL:X2")
  all_ids <- c(registered, x_ids)
  high <- 10
  low <- high - 5e-11
  # Row 1 gives gap = 0 - 10 = -10; row 2 gives 1e-10 - 10 = -10 + 1e-10.
  full_sib <- matrix(
    c(0, 1e-10, -100, -100, -100, -100, 0, 0),
    nrow = length(rows),
    dimnames = list(rows, all_ids)
  )
  paternal <- matrix(
    rep(c(0, 9, low, high), each = length(rows)),
    nrow = length(rows),
    dimnames = list(rows, all_ids)
  )
  maternal <- matrix(
    0,
    nrow = length(rows), ncol = length(all_ids),
    dimnames = list(rows, all_ids)
  )
  context <- list(
    parent_id = c(F1 = "P", F2 = "P", F3 = "Q"),
    role = c(F1 = "sire", F2 = "sire", F3 = "sire"),
    sire_id = c(F1 = "P", F2 = "P", F3 = "Q",
                stats::setNames(c("P", "P"), x_ids)),
    dam_id = c(F1 = "D1", F2 = "D2", F3 = "D3",
               stats::setNames(c("D1", "D2"), x_ids))
  )
  full_predictive <- list(
    predictive_loglik_matrix = full_sib,
    paternal_half_sib_loglik_matrix = paternal,
    maternal_half_sib_loglik_matrix = maternal
  )
  candidates <- data.frame(
    proposed_family_id = x_ids,
    sire_id = c("P", "P"),
    dam_id = c("D1", "D2"),
    stringsAsFactors = FALSE
  )
  groups <- .cross_resolution_groups(
    predictive = list(
      resolution_parent_id = c(F1 = "P", F2 = "P"),
      resolution_role = c(F1 = "sire", F2 = "sire")
    ),
    candidates = candidates,
    reference_check = NULL,
    mating_system = list(allow_sire_reuse = TRUE, allow_dam_reuse = TRUE)
  )
  state <- .cross_state_new(
    test_ids = rows, x_ids = x_ids, top_k = 2L, groups = groups
  )
  state <- .cross_state_absorb(state, seq_along(x_ids), x_ids, list(
    loglik = full_sib[, x_ids, drop = FALSE],
    log_bf = full_sib[, x_ids, drop = FALSE],
    effective = matrix(10L, nrow = length(rows), ncol = length(x_ids),
                       dimnames = list(rows, x_ids)),
    relationship_effective = matrix(10L, nrow = length(rows),
                                    ncol = length(x_ids),
                                    dimnames = list(rows, x_ids)),
    conflict = matrix(0, nrow = length(rows), ncol = length(x_ids),
                      dimnames = list(rows, x_ids)),
    conflict_effective = matrix(10L, nrow = length(rows),
                                ncol = length(x_ids),
                                dimnames = list(rows, x_ids)),
    paternal_half_sib_loglik = paternal[, x_ids, drop = FALSE],
    maternal_half_sib_loglik = maternal[, x_ids, drop = FALSE]
  ))
  bounded_predictive <- list(
    predictive_loglik_matrix = full_sib[, registered, drop = FALSE],
    paternal_half_sib_loglik_matrix = paternal[, registered, drop = FALSE],
    maternal_half_sib_loglik_matrix = maternal[, registered, drop = FALSE]
  )
  expected <- .resolution_gap("F1", rows, full_predictive, context)
  actual <- .resolution_gap_bounded(
    "F1", rows, bounded_predictive, context, state
  )
  expect_identical(actual$gap, expected$gap)
  expect_identical(actual$argmax_member, expected$argmax_member)
  expect_identical(actual$argmax_member[[1L]], "VIRTUAL:X2")
  expect_identical(actual$argmax_hypothesis[[1L]], "PHS")
  # The exact winner gives -10, the earlier near tie would give -10 + 5e-11.
  expect_identical(actual$gap[[1L]], -10)
  tau_resolution_bf <- -10 + 2.5e-11
  expect_true(actual$gap[[1L]] < tau_resolution_bf)
  expect_true(actual$gap[[2L]] > tau_resolution_bf)
})

test_that("bounded state sizing counts the retained records and every group", {
  expect_identical(.cross_state_slots(1L, 10L), 2L)
  expect_identical(.cross_state_slots(2L, 10L), 2L)
  expect_identical(.cross_state_slots(5L, 3L), 3L)
  expect_identical(.cross_state_slots(30L, 28L), 28L)
  base <- .cross_state_bytes(7L, 5L, 28L)
  expect_identical(base, (48 * 5 + 128) * 7 + 64 * 7)
  expect_identical(
    .cross_state_bytes(7L, 5L, 28L, n_groups = 2L) - base,
    2 * (64 * 7 + 64)
  )
  # The state and its transient copy are charged to the block budget. Here
  # one state copy is larger than one candidate column, so a budget that buys
  # three columns without the state buys only one once both copies are
  # counted; leaving either copy out is how a run would allocate past the
  # memory it actually needs.
  n_test <- 55L
  fixed <- .cross_block_fixed_bytes(
    n_test, 120L, "R", state_bytes = 0
  )
  per_column <- .bounded_column_bytes(n_test, 120L)
  budget <- ceiling(
    fixed + (3 * per_column + 0.5) / (1 - .cross_block_safety())
  )
  state_bytes <- .cross_state_bytes(n_test, 5L, 28L)
  expect_identical(
    .cross_state_peak_bytes(n_test, 5L, 28L),
    2 * state_bytes
  )
  expect_identical(
    .cross_block_columns(
      28L, n_test, 120L, budget, "R", "bounded",
      state_bytes = 0
    )$block_columns,
    3L
  )
  expect_identical(
    .cross_block_columns(
      28L, n_test, 120L, budget, "R", "bounded",
      state_bytes = state_bytes
    )$block_columns,
    1L
  )
})
