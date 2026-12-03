testthat::skip_on_cran()
# ============================================================================
# test-parallel-decision.R -- stage four of the optional parallelism (design
# sibswift-X section 10.5, implementation order step 4): the terminal decision
# stage, `.decide_assignments()` in `R/assign.R`.
#
# The stage has two arms and both are covered here:
#
#   * the pure-R arm (`.decide_assignments_piece()`), which decides one
#     individual at a time with `.topk_row()` + `.decide_one()`;
#   * the compiled arm (`.decide_ranked()`), where the per-individual
#     posterior weights and the per-individual top-k rows are **one** dispatch
#     and not two (section 10.5.4: two dispatches for the two loops would pay
#     the dispatch cost twice), while the whole-table columns -- the compiled
#     top-k index, the `assignment` frame, every column computed from
#     whole-matrix subscripts -- stay in the master.
#
# The dispatch machinery itself is exercised in test-parallel.R, the reference check
# stages in test-parallel-check-family.R / test-parallel-check-ref-sib.R and the scoring
# stage in test-parallel-scoring.R. What is pinned here is the loop wired at
# this stage: that the task axis is the test individual, that the blocks are
# merged back by **original position**, that a block that breaks the position
# contract is refused rather than patched, that the merged rows and top-k
# entries are the serial ones value for value (maximum absolute difference
# exactly zero, no tolerance), and that failures and warnings still name the
# block they came from.
#
# Most tests call the stage's two entries directly, with the arguments of one
# real assignment per arm recorded on the way past (`.decision_capture()`);
# that keeps a file about one stage from paying for a whole pipeline run per
# case. The end-to-end tests run `assign_families()` for real, in both arms.
#
# Comparisons never cross arms: the two arms are the pre-existing R/C++
# contrast of section 12.1 (compared with a tolerance there), and the
# comparisons made here -- serial against parallel, within one arm -- carry no
# tolerance at all.
# ============================================================================

.decision_fixture <- function(n_families = 6L, n_snps = 400L,
                              n_offspring_per_family = 4L,
                              n_unknown = 2L, seed = 90210L) {
  sim <- simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = n_offspring_per_family,
    n_ref_sibs_per_family = 3L,
    n_unknown = n_unknown,
    missing_rate = 0.02,
    error_rate = 0.001,
    ref_sib_mislabel_rate = 0.2,
    seed = seed
  )
  list(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    assign_ids = setdiff(names(sim$true_labels), sim$ref_sibs$individual_id)
  )
}

.decision_run <- function(fx, n_cores = 1L, backend = "R") {
  suppressMessages(assign_families(
    genotype = fx$genotype,
    parents = fx$parents,
    ref_sibs = fx$ref_sibs,
    test_ids = fx$assign_ids,
    backend = backend,
    n_cores = n_cores
  ))
}

# The two things this stage produces.
.decision_surface <- function(result) {
  list(assignment = result$assignment, topk = result$topk)
}

.decision_cache <- new.env(parent = emptyenv())

# One real assignment per arm, with that arm's decision entry recorded on the
# way through: the arguments it was called with, and the value it returned.
# Calling the entry directly with those arguments is what lets the tests below
# reach the stage -- one arm at a time -- without paying for a whole assignment
# every time. Memoised: every test in this file reads the same capture.
.decision_capture <- function() {
  if (!is.null(.decision_cache$captured)) {
    return(.decision_cache$captured)
  }
  plain <- getFromNamespace(".decide_assignments", test_pkg_name()) # nolint: object_usage_linter. # helper fn
  ranked <- getFromNamespace(".decide_ranked", test_pkg_name()) # nolint: object_usage_linter. # helper fn
  fx <- .decision_fixture()
  capture_arm <- function(backend) {
    recorded <- new.env(parent = emptyenv())
    recorded$args <- NULL
    recorded$result <- NULL
    # Each arm is captured at its own entry, and only that entry is mocked: the
    # two entries take different arguments -- the compiled one is handed the
    # ranked table the pure-R one builds for it -- so a single mock standing in
    # for both would hand one arm the other arm's arguments. With the compiled
    # entry mocked, the real `.decide_assignments()` still runs and is what
    # calls it, which is also how the recorded arguments stay the ones a real
    # assignment passes.
    entry <- if (backend == "R") plain else ranked
    entry_mock <- function(...) {
      value <- entry(...)
      if (is.null(recorded$args)) {
        recorded$args <- list(...)
        recorded$result <- value
      }
      value
    }
    if (backend == "R") {
      testthat::with_mocked_bindings(
        .decision_run(fx, 1L, backend = "R"),
        .decide_assignments = entry_mock,
        .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
      )
    } else {
      testthat::with_mocked_bindings(
        .decision_run(fx, 1L, backend = "cpp"),
        .decide_ranked = entry_mock,
        .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
      )
    }
    list(args = recorded$args, result = recorded$result)
  }
  .decision_cache$captured <- list(
    R = capture_arm("R"),
    cpp = capture_arm("cpp"),
    fx = fx
  )
  .decision_cache$captured
}

# One call of one arm of the stage, at a given lane count. The arm's own
# captured arguments are used as they are: they already carry the matrices the
# real run built for that arm.
.decision_stage <- function(n_cores, arm = c("R", "cpp")) {
  arm <- match.arg(arm)
  captured <- .decision_capture()[[arm]]
  args <- captured$args
  args$n_cores <- n_cores
  entry <- if (arm == "R") ".decide_assignments" else ".decide_ranked"
  do.call(getFromNamespace(entry, test_pkg_name()), args) # nolint: object_usage_linter. # helper fn
}

.decision_ids <- function(arm = c("R", "cpp")) {
  arm <- match.arg(arm)
  .decision_capture()[[arm]]$args$test_ids
}

# Every column of the assignment frame and every element of the top-k list,
# compared field for field. Floats are compared with `identical()`: the design
# asks for a maximum absolute difference of exactly zero between the serial and
# the parallel run of the same arm, and a tolerance has no place in that
# judgement.
.decision_expect_identical <- function(serial, many, label) {
  # `testthat::` on every call: inside a function definition the linter cannot
  # see the test environment's expectations, so an unqualified call reads as an
  # undefined global.
  testthat::expect_identical(names(many$assignment), names(serial$assignment), info = label)
  for (column in names(serial$assignment)) {
    testthat::expect_identical(
      many$assignment[[column]], serial$assignment[[column]],
      info = paste(label, ":", column)
    )
  }
  testthat::expect_identical(names(many$topk), names(serial$topk), info = label)
  for (individual in names(serial$topk)) {
    testthat::expect_identical(
      many$topk[[individual]], serial$topk[[individual]],
      info = paste(label, ":", individual)
    )
  }
  invisible(NULL)
}

# The worst absolute difference over the double columns, reported next to the
# strict comparison: the number that has to read exactly 0.
.decision_worst_difference <- function(serial, many) {
  worst <- 0
  for (column in names(serial$assignment)) {
    if (!is.double(serial$assignment[[column]])) {
      next
    }
    a <- serial$assignment[[column]]
    b <- many$assignment[[column]]
    finite <- is.finite(a) & is.finite(b)
    if (any(finite)) {
      worst <- max(worst, max(abs(a[finite] - b[finite])))
    }
  }
  worst
}

test_that("without a lane request the decision stage keeps the original path", {
  captured <- .decision_capture()
  dispatched <- 0L
  testthat::local_mocked_bindings(
    .parallel_map_blocks = function(blocks, fun, n_cores) {
      dispatched <<- dispatched + 1L
      stop("the serial path must not dispatch blocks")
    }
  )
  set.seed(11L)
  before <- .Random.seed
  plain <- .decision_stage(1L, arm = "R")
  expect_identical(.Random.seed, before)
  compiled <- .decision_stage(1L, arm = "cpp")
  expect_identical(.Random.seed, before)
  expect_identical(dispatched, 0L)
  # Called directly with `n_cores = 1L`, each arm reproduces -- value for value
  # -- what it returned inside the real assignment the capture came from.
  expect_identical(plain, captured$R$result)
  expect_identical(compiled, captured$cpp$result)
})

test_that("a whole assignment at one lane is the whole assignment at another", {
  skip_without_fork()
  fx <- .decision_capture()$fx
  lanes <- test_lanes(3L)
  serial <- .decision_run(fx, 1L, backend = "R")
  many <- .decision_run(fx, lanes, backend = "R")
  .decision_expect_identical(serial, many, "assignment, pure-R arm")
  expect_identical(.decision_worst_difference(serial, many), 0)
  # The run record is the one intended difference, and it says which lane count
  # was actually used and which was asked for.
  expect_identical(many$params$n_cores, lanes)
  expect_identical(many$params$n_cores_requested, lanes)
  expect_identical(serial$params$n_cores, 1L)
})

test_that("both arms are value for value the serial rows at every lane count", {
  skip_without_fork()
  n_test <- length(.decision_ids("R"))
  lane_counts <- unique(test_lanes(c(2L, 3L, 5L), tasks = n_test))
  # 26 test individuals over 5 lanes cut 6 + 5 + 5 + 5 + 5: deliberately uneven,
  # so a merge that assumed equal blocks fails here. Five lanes is more than the
  # check environment allows, where the sweep stops at the two it permits
  # (helper-package.R).
  expect_gt(length(unique(lengths(parallel::splitIndices(n_test, 5L)))), 1L)
  for (arm in c("R", "cpp")) {
    serial <- .decision_stage(1L, arm = arm)
    for (n_cores in lane_counts) {
      many <- .decision_stage(n_cores, arm = arm)
      label <- paste("arm", arm, "at", n_cores, "lanes")
      .decision_expect_identical(serial, many, label)
      expect_identical(.decision_worst_difference(serial, many), 0, info = label)
      # NAs keep their positions and their count: a missing value must not
      # become a zero, an empty row, or nothing at all.
      expect_identical(
        is.na(many$assignment), is.na(serial$assignment),
        info = label
      )
      expect_identical(
        vapply(many$topk, function(k) sum(is.na(k$score)), integer(1)),
        vapply(serial$topk, function(k) sum(is.na(k$score)), integer(1)),
        info = label
      )
    }
  }
})

test_that("the split is the one the design pins, and the rows merge by position", {
  skip_without_fork()
  ids <- .decision_ids("R")
  n_test <- length(ids)
  seen <- list()
  original <- getFromNamespace(".parallel_map_blocks", test_pkg_name())
  testthat::local_mocked_bindings(
    .parallel_map_blocks = function(blocks, fun, n_cores) {
      seen[[length(seen) + 1L]] <<- list(blocks = blocks, n_cores = n_cores)
      original(blocks, fun, n_cores)
    }
  )
  lanes <- test_lanes(3L)
  result <- .decision_stage(lanes, arm = "R")
  expect_length(seen, 1L)
  expect_identical(seen[[1L]]$blocks, parallel::splitIndices(n_test, lanes))
  expect_identical(seen[[1L]]$n_cores, lanes)
  # The blocks are contiguous spans covering every individual exactly once, and
  # the merged top-k list is the test-id sequence, in the original order.
  expect_identical(
    unlist(seen[[1L]]$blocks, use.names = FALSE),
    seq_len(n_test)
  )
  expect_identical(names(result$topk), ids)
  expect_identical(result$assignment$individual_id, ids)
})

test_that("a lane request past the test count is capped by the test count", {
  skip_without_fork()
  ids <- .decision_ids("cpp")
  # The subject is the cap itself: the request here is deliberately past the
  # test count, so the dispatch really is as wide as the test count and not a
  # lane count this session may reduce to what it allows (helper-package.R).
  skip_beyond_core_limit(length(ids))
  seen <- NULL
  original <- getFromNamespace(".parallel_map_blocks", test_pkg_name())
  testthat::local_mocked_bindings(
    .parallel_map_blocks = function(blocks, fun, n_cores) {
      seen <<- blocks
      original(blocks, fun, n_cores)
    }
  )
  result <- .decision_stage(length(ids) + 4L, arm = "cpp")
  expect_length(seen, length(ids))
  expect_true(all(lengths(seen) == 1L))
  serial <- .decision_stage(1L, arm = "cpp")
  .decision_expect_identical(serial, result, "capped lane count, compiled arm")
})

test_that("the compiled arm decides both per-individual pieces in one dispatch", {
  skip_without_fork()
  ids <- .decision_ids("cpp")
  calls <- 0L
  original <- getFromNamespace(".parallel_map_blocks", test_pkg_name())
  testthat::local_mocked_bindings(
    .parallel_map_blocks = function(blocks, fun, n_cores) {
      calls <<- calls + 1L
      original(blocks, fun, n_cores)
    }
  )
  lanes <- test_lanes(4L)
  result <- .decision_stage(lanes, arm = "cpp")
  # One dispatch for the whole stage. The posterior weights and the top-k rows
  # are two loops in the serial code (design section 10.5.4); dispatching them
  # separately would pay the dispatch cost twice and would show up here as two.
  expect_identical(calls, 1L)
  serial <- .decision_stage(1L, arm = "cpp")
  .decision_expect_identical(serial, result, "one dispatch, compiled arm")
  expect_identical(.decision_worst_difference(serial, result), 0)
  expect_identical(names(result$topk), ids)
  # The lane count reached this entry from the assignment that called it: the
  # capture ran at a single lane.
  expect_identical(.decision_capture()$cpp$args$n_cores, 1L)
  expect_identical(.decision_capture()$R$args$n_cores, 1L)
})

test_that("the merge refuses a piece that breaks the position contract", {
  merge_rows <- getFromNamespace(".merge_decision_pieces", test_pkg_name())
  merge_ranked <- getFromNamespace(".merge_ranked_pieces", test_pkg_name())
  ids <- paste0("T", 1:6)
  piece <- function(rows) {
    topk <- lapply(rows, function(i) data.frame(rank = 1L, family_id = "F1"))
    names(topk) <- ids[rows]
    list(
      rows = rows,
      assignment_rows = lapply(rows, function(i) data.frame(individual_id = ids[[i]])),
      topk = topk,
      posterior_family = rep(0.5, length(rows)),
      posterior_unknown = rep(0.5, length(rows))
    )
  }
  good <- list(piece(1:3), piece(4:6))
  expect_identical(length(merge_rows(good, ids)$assignment_rows), 6L)
  expect_identical(names(merge_rows(good, ids)$topk), ids)
  expect_identical(length(merge_ranked(good, ids)$posterior_family), 6L)

  # A gap: the second block starts one individual late.
  expect_error(merge_rows(list(piece(1:3), piece(5:6)), ids), "original positions")
  # A duplicate: the second block repeats the first block's positions.
  expect_error(merge_rows(list(piece(1:3), piece(1:3)), ids), "original positions")
  # A short cover: the blocks stop early.
  expect_error(merge_rows(list(piece(1:3)), ids), "cover 3 of 6")
  # A renamed top-k entry: the names are the merge key, not decoration.
  renamed <- list(piece(1:3), piece(4:6))
  names(renamed[[2L]]$topk) <- rev(ids[4:6])
  expect_error(merge_rows(renamed, ids), "original positions")
  # One assignment row too few for a block's individual count.
  truncated <- list(piece(1:3), piece(4:6))
  truncated[[2L]]$assignment_rows <- truncated[[2L]]$assignment_rows[1:2]
  expect_error(merge_rows(truncated, ids), "assignment row")
  # The compiled arm checks its own payload the same way.
  short_posterior <- list(piece(1:3), piece(4:6))
  short_posterior[[2L]]$posterior_family <- 0.5
  expect_error(merge_ranked(short_posterior, ids), "posterior weights")

  # Rows inside a piece have swapped places: each row is a well-formed one-row
  # data.frame with complete column names and types, and only the
  # `individual_id` reveals that it is not the row for that position. Merging is
  # positional, so all the checks above still pass and a swapped row is written
  # back as the individual at that position.
  reordered <- list(piece(1:3), piece(4:6))
  reordered[[2L]]$assignment_rows <- rev(reordered[[2L]]$assignment_rows)
  expect_error(merge_rows(reordered, ids), "another individual")

  # Column names match but types do not: `rbind()` widens the whole column to
  # the widest type, and the merged values show no difference on the spot.
  drifted <- list(piece(1:3), piece(4:6))
  drifted[[2L]]$assignment_rows <- list(
    data.frame(individual_id = ids[[4L]], score = 1L, stringsAsFactors = FALSE),
    data.frame(individual_id = ids[[5L]], score = 1.5, stringsAsFactors = FALSE),
    data.frame(individual_id = ids[[6L]], score = 3L, stringsAsFactors = FALSE)
  )
  expect_error(merge_rows(drifted, ids), "different shape")

  # A row that is not a one-row data.frame: the first row of a piece fixes the
  # names and types for all columns in that piece, so if it is itself malformed
  # it is refused immediately; later malformed rows are refused by the "different
  # shape" rule above.
  malformed_head <- list(piece(1:3), piece(4:6))
  malformed_head[[2L]]$assignment_rows[[1L]] <- data.frame(
    individual_id = ids[4:5], stringsAsFactors = FALSE
  )
  expect_error(merge_rows(malformed_head, ids), "one-row data frame")

  malformed_tail <- list(piece(1:3), piece(4:6))
  malformed_tail[[2L]]$assignment_rows[[2L]] <- data.frame(
    individual_id = ids[4:5], stringsAsFactors = FALSE
  )
  expect_error(merge_rows(malformed_tail, ids), "different shape")
})

test_that("a block that fails stops the call, and the block is named", {
  skip_without_fork()
  ids <- .decision_ids("R")
  lanes <- test_lanes(3L)
  blocks <- parallel::splitIndices(length(ids), lanes)
  target <- ids[[blocks[[2L]][[1L]]]]
  original <- getFromNamespace(".decide_assignments_piece", test_pkg_name())
  testthat::local_mocked_bindings(
    .decide_assignments_piece = function(rows, ...) {
      if (target %in% ids[rows]) {
        stop("this individual cannot be decided")
      }
      original(rows = rows, ...)
    }
  )
  expect_error(
    .decision_stage(lanes, arm = "R"),
    paste0(
      "Block 2 of ", lanes, " \\(size ", length(blocks[[2L]]), "\\) failed",
      ".*this individual cannot be decided"
    )
  )
  # At one lane there is no block envelope to report from: the error is the one
  # the failing individual raised, and no partial result comes back with it.
  expect_error(
    .decision_stage(1L, arm = "R"),
    "this individual cannot be decided"
  )
})

test_that("a warning inside a block comes back with its content and class", {
  skip_without_fork()
  ids <- .decision_ids("R")
  blocks <- parallel::splitIndices(length(ids), 2L)
  target <- ids[[blocks[[2L]][[1L]]]]
  original <- getFromNamespace(".decide_assignments_piece", test_pkg_name())
  testthat::local_mocked_bindings(
    .decide_assignments_piece = function(rows, ...) {
      if (target %in% ids[rows]) {
        warning(structure(
          class = c("sibswift_decision_test_warning", "warning", "condition"),
          list(message = "this individual has thin evidence", call = NULL)
        ))
      }
      original(rows = rows, ...)
    }
  )
  expect_warning(
    result <- .decision_stage(2L, arm = "R"),
    "thin evidence",
    class = "sibswift_decision_test_warning"
  )
  # The warning is not a substitute for the answer: the rows still come back.
  expect_identical(nrow(result$assignment), length(ids))
  expect_identical(names(result$topk), ids)
})

test_that("a lane request of one is the serial path, whatever the entry says", {
  # The stage is reached from `assign_families()` with the resolved lane count; at
  # one lane nothing below the entry may dispatch.
  dispatched <- 0L
  testthat::local_mocked_bindings(
    .parallel_map_blocks = function(blocks, fun, n_cores) {
      dispatched <<- dispatched + 1L
      stop("one lane must not dispatch blocks")
    }
  )
  fx <- .decision_capture()$fx
  plain <- .decision_run(fx)
  explicit <- .decision_run(fx, 1L)
  expect_identical(dispatched, 0L)
  expect_identical(.decision_surface(plain), .decision_surface(explicit))
  expect_identical(plain$params$n_cores, 1L)
  expect_identical(plain$params$n_cores_requested, 1L)
})

test_that("no test individual means no dispatch for this stage, and only it", {
  skip_without_fork()
  # A task count of zero is zero for the stage that has no tasks, not for the
  # whole call: the reference check stage's task axis is the family count, which does not
  # depend on the number of test individuals (design section 10.5.5, item 7).
  expect_null(getFromNamespace(".decide_blocks", test_pkg_name())(0L, 4L))
  expect_null(getFromNamespace(".decide_blocks", test_pkg_name())(1L, 4L))
  expect_identical(
    getFromNamespace(".decide_blocks", test_pkg_name())(7L, 4L),
    parallel::splitIndices(7L, 4L)
  )
  forked <- 0L
  original_fork <- getFromNamespace(".parallel_fork", test_pkg_name())
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      original_fork(jobs, fun, jit_level, ...)
    }
  )
  captured <- .decision_capture()
  empty <- captured$R$args
  empty$test_ids <- character(0L)
  for (name in c(
    "score_mat", "conditional_score_mat", "effective_mat", "reliability_mat",
    "conflict_mat", "conflict_effective_mat"
  )) {
    empty[[name]] <- empty[[name]][0L, , drop = FALSE]
  }
  empty$n_cores <- 4L
  decided <- do.call(
    getFromNamespace(".decide_assignments", test_pkg_name()), empty
  )
  expect_identical(forked, 0L)
  expect_null(decided$assignment)
  expect_length(decided$topk, 0L)
  # The ref_check stage, on the same fixture, does dispatch for the family axis.
  fx <- captured$fx
  check_lanes <- test_lanes(4L)
  suppressMessages(check_reference_records(
    fx$genotype, fx$parents, fx$ref_sibs, n_cores = check_lanes
  ))
  expect_gt(forked, 0L)
})

test_that("every decision call site forwards its lane count", {
  decision_calls <- function(fn) {
    found <- list()
    walk <- function(node) {
      if (!is.call(node)) {
        return(invisible(NULL))
      }
      if (identical(node[[1L]], quote(.decide_assignments))) {
        found[[length(found) + 1L]] <<- node
      }
      for (i in seq_along(node)) {
        if (is.call(node[[i]])) {
          walk(node[[i]])
        }
      }
      invisible(NULL)
    }
    walk(body(fn))
    found
  }
  for (site in list(assign_families = assign_families)) {
    calls <- decision_calls(site)
    expect_gt(length(calls), 0L)
    for (call in calls) {
      args <- as.list(call)[-1L]
      expect_true(
        "n_cores" %in% names(args) && identical(args$n_cores, quote(n_cores)),
        info = paste(utils::head(deparse(call), 6L), collapse = " ")
      )
    }
  }
})

test_that("terminal reject strings follow the seven rules in order", {
  reject_reasons <- getFromNamespace(".reject_reasons", test_pkg_name())
  context <- list(
    min_effective = 10L,
    tau_known = 0,
    tau_gap = 1,
    max_conflict = 0.1
  )
  base <- list(
    conditional_score = 1,
    effective = 10L,
    assignment_ready = TRUE,
    family_identifiable = TRUE,
    score_gap = 2,
    conflict = 0,
    conflict_effective = 10L
  )
  reject_string <- function(...) {
    arguments <- utils::modifyList(base, list(...))
    do.call(reject_reasons, c(arguments, list(context = context)))
  }

  expect_identical(reject_string(), "")
  expect_identical(
    reject_string(conditional_score = NA_real_),
    "no_supported_evidence;"
  )
  expect_identical(
    reject_string(effective = 9L),
    "insufficient_effective_markers;"
  )
  expect_identical(
    reject_string(conditional_score = -1),
    "known_vs_unknown_below_threshold;"
  )
  expect_identical(
    reject_string(assignment_ready = FALSE),
    "reference_family_not_ready;"
  )
  expect_identical(
    reject_string(family_identifiable = FALSE),
    "non_identifiable_family_set;"
  )
  expect_identical(
    reject_string(score_gap = 0.5),
    "insufficient_gap;"
  )
  expect_identical(
    reject_string(conflict = 0.2),
    "conflict_too_high;"
  )
  expect_identical(
    reject_string(
      conditional_score = NA_real_,
      effective = 0L,
      assignment_ready = FALSE,
      family_identifiable = FALSE,
      score_gap = 0,
      conflict = 0.2
    ),
    paste0(
      "no_supported_evidence;insufficient_effective_markers;",
      "reference_family_not_ready;non_identifiable_family_set;",
      "insufficient_gap;conflict_too_high;"
    )
  )
  expect_identical(
    reject_string(
      conditional_score = -1,
      effective = 0L,
      assignment_ready = FALSE,
      family_identifiable = FALSE,
      score_gap = 0,
      conflict = 0.2
    ),
    paste0(
      "insufficient_effective_markers;known_vs_unknown_below_threshold;",
      "reference_family_not_ready;non_identifiable_family_set;",
      "insufficient_gap;conflict_too_high;"
    )
  )
  expect_identical(
    reject_reasons(
      numeric(0), integer(0), logical(0), logical(0), numeric(0),
      numeric(0), integer(0), context
    ),
    character(0)
  )
})

test_that("terminal reject strings vectorise over NA, NaN and infinite inputs", {
  reject_reasons <- getFromNamespace(".reject_reasons", test_pkg_name())
  context <- list(
    min_effective = 10L,
    tau_known = 0,
    tau_gap = 1,
    max_conflict = 0.1
  )
  cases <- data.frame(
    conditional_score = c(
      1, NA, NaN, Inf, -Inf, rep(1, 12)
    ),
    effective = c(rep(10L, 16), 9L),
    assignment_ready = c(rep(TRUE, 10), FALSE, rep(TRUE, 6)),
    family_identifiable = c(rep(TRUE, 9), FALSE, rep(TRUE, 7)),
    score_gap = c(
      2, 2, 2, 2, 2, NA, NaN, Inf, 0, 2, 2, 2, 2, 2, 2, 2, 0
    ),
    conflict = c(
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, NA, Inf, 0.2, 0.2, 0.2, 0.2
    ),
    conflict_effective = c(rep(10L, 14), 9L, NA_integer_, 10L)
  )
  expected <- c(
    "",
    "no_supported_evidence;",
    "no_supported_evidence;",
    "",
    "known_vs_unknown_below_threshold;",
    "",
    "",
    "",
    "insufficient_gap;",
    "non_identifiable_family_set;",
    "reference_family_not_ready;",
    "",
    "",
    "conflict_too_high;",
    "",
    "",
    "insufficient_effective_markers;insufficient_gap;conflict_too_high;"
  )
  got <- reject_reasons(
    cases$conditional_score,
    cases$effective,
    cases$assignment_ready,
    cases$family_identifiable,
    cases$score_gap,
    cases$conflict,
    cases$conflict_effective,
    context,
    error_on_na = FALSE
  )
  expect_identical(got, expected)
})

test_that("a row without a best family keeps only no_supported_evidence", {
  reject_reasons <- getFromNamespace(".reject_reasons", test_pkg_name())
  context <- list(
    min_effective = 10L,
    tau_known = 0,
    tau_gap = 1,
    max_conflict = 0.1
  )
  got <- reject_reasons(
    conditional_score = c(1, NA, 1, 1),
    effective = c(0L, 0L, 0L, 10L),
    assignment_ready = c(FALSE, FALSE, TRUE, TRUE),
    family_identifiable = c(FALSE, FALSE, TRUE, TRUE),
    score_gap = c(0, 0, 0, 2),
    conflict = c(0.2, 0.2, 0, 0),
    conflict_effective = c(10L, 10L, 10L, 10L),
    context,
    has_best = c(FALSE, FALSE, FALSE, TRUE),
    error_on_na = FALSE
  )
  expect_identical(
    got,
    c(
      "no_supported_evidence;",
      "no_supported_evidence;",
      "no_supported_evidence;",
      ""
    )
  )
})

test_that("strict callers keep the original missing-value errors", {
  reject_reasons <- getFromNamespace(".reject_reasons", test_pkg_name())
  context <- list(
    min_effective = 10L,
    tau_known = 0,
    tau_gap = 1,
    max_conflict = 0.1
  )
  base <- list(
    conditional_score = 1,
    effective = 10L,
    assignment_ready = TRUE,
    family_identifiable = TRUE,
    score_gap = 2,
    conflict = 0,
    conflict_effective = 10L
  )
  reject_string <- function(..., error_on_na = TRUE) {
    arguments <- utils::modifyList(base, list(...))
    do.call(
      reject_reasons,
      c(arguments, list(context = context, error_on_na = error_on_na))
    )
  }
  missing_message <- "missing value where TRUE/FALSE needed"

  expect_error(reject_string(effective = NA_integer_), missing_message)
  expect_error(reject_string(effective = NaN), missing_message)
  expect_error(reject_string(assignment_ready = NA), missing_message)
  expect_error(reject_string(family_identifiable = NA), missing_message)
  expect_error(
    reject_string(conflict_effective = NA_integer_, conflict = 0.2),
    missing_message
  )
  expect_error(
    reject_string(conflict_effective = NaN, conflict = 0.2),
    missing_message
  )

  # `conflict_effective = NA` is only an error when a finite `conflict`
  # actually exceeds `max_conflict`; low, equal and non-finite conflicts
  # leave `conflict_high` FALSE rather than NA.
  expect_identical(reject_string(conflict_effective = NA_integer_, conflict = 0), "")
  expect_identical(reject_string(conflict_effective = NA_integer_, conflict = 0.1), "")
  expect_identical(reject_string(conflict_effective = NA_integer_, conflict = Inf), "")
  expect_identical(reject_string(conflict_effective = NA_integer_, conflict = NaN), "")
  expect_identical(reject_string(conflict_effective = NA_integer_, conflict = NA_real_), "")
  expect_identical(
    reject_string(conflict = 0.2, conflict_effective = 10L),
    "conflict_too_high;"
  )
  expect_identical(reject_string(conflict = 0.2, conflict_effective = 9L), "")
  expect_identical(reject_string(conflict = 0, conflict_effective = 10L), "")
  expect_identical(reject_string(conflict = Inf, conflict_effective = 10L), "")

  # The ranked call passes `error_on_na = FALSE`; all four NA inputs keep the
  # original `flag %in% TRUE` tolerance instead of raising.
  expect_identical(reject_string(effective = NA_integer_, error_on_na = FALSE), "")
  expect_identical(reject_string(assignment_ready = NA, error_on_na = FALSE), "")
  expect_identical(reject_string(family_identifiable = NA, error_on_na = FALSE), "")
  expect_identical(
    reject_string(
      conflict_effective = NA_integer_,
      conflict = 0.2,
      error_on_na = FALSE
    ),
    ""
  )
  expect_identical(
    reject_string(
      conditional_score = c(1, 1),
      effective = c(NA_integer_, 10L),
      assignment_ready = c(NA, TRUE),
      family_identifiable = c(NA, TRUE),
      conflict_effective = c(NA_integer_, 10L),
      conflict = c(0.2, 0),
      error_on_na = FALSE
    ),
    c("", "")
  )
})
