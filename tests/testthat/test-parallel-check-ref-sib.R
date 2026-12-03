testthat::skip_on_cran()
# ============================================================================
# test-parallel-check-ref-sib.R -- stage two of the optional parallelism (design
# sibswift-X section 10.5, implementation order step 2): the reference-sibling
# leave-one-out scoring inside each round of the reference-sibling ref_check,
# `.ref_sib_loo_scores()`.
#
# The dispatch itself is exercised in test-parallel.R and the family loops in
# test-parallel-ref_check-family.R. This file is about the loop that was wired here:
# that the round's reference-sibling count is the task axis, that every task of a round
# reads the same complete responsibility vector, family models and leave-one-out
# cache, that the master keeps the responsibility update and the stopping rule,
# that the merged object is the serial object, and that failures and warnings
# still name the reference sibling they came from.
# ============================================================================

.ref_sib_fixture <- function(n_families = 4L, n_snps = 300L,
                            n_ref_sibs_per_family = 3L,
                            ref_sib_mislabel_rate = 0, seed = 4242L) {
  sim <- simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = n_ref_sibs_per_family,
    n_unknown = 0L,
    ref_sib_mislabel_rate = ref_sib_mislabel_rate,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  )
  list(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$ref_sibs)
}

# The two-round shape: the first round moves responsibilities and the second
# settles them, so both the per-round dispatch and the master-side update
# between rounds are really exercised.
.ref_sib_round_fixture <- function(seed = 4242L) {
  .ref_sib_fixture(
    n_snps = 200L, n_ref_sibs_per_family = 6L,
    ref_sib_mislabel_rate = 0.3, seed = seed
  )
}

# Two of the four families carry parent records the parent ref_check cannot verify,
# which is what makes the reference check run its reference-sibling stage a second time.
.ref_sib_parent_error_fixture <- function(seed = 17L) {
  sim <- simulate_sibship_data(
    n_families = 4L, n_snps = 400L, n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 3L, n_unknown = 0L, missing_rate = 0.01,
    error_rate = 0.001, parent_error_rate = 0.5, seed = seed
  )
  list(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$ref_sibs)
}

.ref_sib_run <- function(fx, n_cores = 1L, ...) {
  suppressMessages(check_reference_records(
    fx$genotype, fx$parents, fx$ref_sibs,
    n_cores = n_cores, ...
  ))
}

# The two run-record fields are the only intended difference between lane
# counts; everything else in the object has to match.
.ref_sib_without_run_record <- function(x) {
  x$params$n_cores <- NULL
  x$params$n_cores_requested <- NULL
  x
}

# A recorder that survives the fork: each call appends its own file, so nothing
# depends on two processes agreeing on one file offset.
.ref_sib_recorder <- function(dir) {
  function(...) {
    dots <- list(...)
    fields <- paste(
      names(dots),
      vapply(dots, function(v) paste(v, collapse = ","), character(1)),
      sep = "="
    )
    writeLines(
      paste(fields, collapse = "|"),
      file.path(dir, paste0(Sys.getpid(), "-", basename(tempfile("rec"))))
    )
  }
}

.ref_sib_record_lines <- function(dir) {
  files <- list.files(dir, full.names = TRUE)
  sort(unlist(lapply(files, readLines), use.names = FALSE))
}

test_that("without a lane request the reference-sibling stage keeps the original path", {
  fx <- .ref_sib_fixture()
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("the serial path must not fork")
    }
  )
  set.seed(1L)
  before <- .Random.seed
  default <- .ref_sib_run(fx)
  expect_identical(.Random.seed, before)
  explicit <- .ref_sib_run(fx, 1L)
  expect_identical(.Random.seed, before)
  expect_identical(forked, 0L)
  expect_identical(default, explicit)
  expect_identical(default$params$n_cores, 1L)
  expect_identical(default$params$n_cores_requested, 1L)
})

test_that("the whole ref_check object is identical at every lane count", {
  fx <- .ref_sib_round_fixture()
  lane_counts <- unique(c(1L, test_lanes(c(2L, 3L, 4L, 9L))))
  runs <- lapply(lane_counts, function(n_cores) .ref_sib_run(fx, n_cores))
  serial <- runs[[1L]]
  # The fixture has to be a multi-round one, or the per-round dispatch below
  # would never run twice.
  expect_identical(serial$convergence$iterations, 2L)
  expect_length(serial$convergence$max_change_trace, 2L)

  for (i in seq_along(lane_counts)[-1L]) {
    expect_identical(
      .ref_sib_without_run_record(runs[[i]]),
      .ref_sib_without_run_record(serial),
      info = paste("n_cores =", lane_counts[[i]])
    )
  }

  # The surface the design names for this stage, field by field: the reference check
  # tables, the Bayes factors and evidence counts of the leave-one-out scores,
  # the responsibilities, the iteration count, the damping and the convergence
  # trace, the isolation records and equivalence sets, and the permutation
  # results. Read off the widest lane count this session ran.
  many <- runs[[length(runs)]]
  for (field in c("ref_sib_log_bf_matrix", "ref_sib_effective_marker_count",
                  "ref_sibs", "parents", "bundles", "families",
                  "provisional_parent_pairs", "component_ambiguity",
                  "checked_ref_sibs", "checked_parents", "convergence",
                  "permutation_applied", "ref_sibs_original")) {
    expect_identical(many[[field]], serial[[field]], info = field)
  }

  # The scored matrix keeps the reference-sibling axis in its original order and one
  # column per family: the merge is positional and must not reorder.
  family_ids <- names(.normalize_parents(fx$parents, fx$genotype))
  expect_identical(
    rownames(many$ref_sib_log_bf_matrix), fx$ref_sibs$individual_id
  )
  expect_identical(
    colnames(many$ref_sib_log_bf_matrix), family_ids
  )
  expect_identical(
    dim(many$ref_sib_log_bf_matrix), dim(serial$ref_sib_log_bf_matrix)
  )
})

test_that("the reference-sibling axis is split, and each round's tasks read it whole", {
  # What each task was handed is observed through a recorder planted in this
  # session: a forked child inherits it, a socket worker -- a fresh session
  # running the installed package -- does not. Without forking the observation
  # is not available, so the test is not either; the socket path's own
  # coverage is in test-parallel-backend.R.
  skip_without_fork()
  fx <- .ref_sib_round_fixture()
  n_ref_sib <- nrow(fx$ref_sibs)
  n_family <- length(names(.normalize_parents(fx$parents, fx$genotype)))
  original <- .ref_sib_loo_cell

  collect <- function(n_cores) {
    dir <- tempfile("ref_sib-cells-")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    record <- .ref_sib_recorder(dir)
    # Which scoring build each cell belongs to, and what that build decided
    # (design 10.5.8.3). The index is set before the scoring call, so a fork
    # inherits the value of the build it is part of.
    builds <- new.env(parent = emptyenv())
    builds$index <- 0L
    builds$modes <- character(0)
    builds$affected <- list()
    original_scores <- .ref_sib_loo_scores
    testthat::local_mocked_bindings(
      .ref_sib_loo_cell = function(ii, ref_sibs, family_ids, responsibility,
                                       weighted_ref_sibs, model, cache,
                                       ref_sib_geno) {
        record(
          build = builds$index,
          ii = ii,
          individual_id = ref_sibs$individual_id[[ii]],
          # What this call was handed: the round's complete responsibility
          # vector and the complete reference-sibling table. The family context is every
          # family in a full build and the affected families in a partial one.
          n_responsibility = length(responsibility),
          n_ref_sibs = nrow(ref_sibs),
          n_cache_families = length(cache$parent_count),
          n_model_families = dim(model$predictive_obs)[[1L]],
          responsibility = paste(format(responsibility, digits = 17L),
                                 collapse = ",")
        )
        original(ii, ref_sibs, family_ids, responsibility, weighted_ref_sibs,
                 model, cache, ref_sib_geno)
      },
      .ref_sib_loo_scores = function(...) {
        builds$index <- builds$index + 1L
        out <- original_scores(...)
        state <- list(...)$state
        builds$modes <- c(builds$modes, state$last_mode)
        builds$affected[[builds$index]] <- state$last_affected
        out
      },
      .package = test_pkg_name()
    )
    out <- suppressMessages(check_reference_records(
      fx$genotype, fx$parents, fx$ref_sibs, n_cores = n_cores
    ))
    list(
      result = out,
      lines = .ref_sib_record_lines(dir),
      modes = builds$modes,
      affected = builds$affected
    )
  }

  serial <- collect(1L)
  many <- collect(test_lanes(3L))

  field <- function(lines, name) {
    sub(paste0("^.*(?:\\||^)", name, "=([^|]*).*$"), "\\1", lines)
  }
  expected_ids <- function(run) {
    lapply(seq_along(run$modes), function(index) {
      switch(run$modes[[index]],
        full = fx$ref_sibs$individual_id,
        none = character(0),
        partial = fx$ref_sibs$individual_id[
          fx$ref_sibs$family_id %in% run$affected[[index]]
        ]
      )
    })
  }
  # The two-round fixture still rebuilds in full in at least two builds and
  # ends on a build whose effective weights did not move. Every build scores
  # exactly the reference siblings the affected-family rules select: all reference siblings in a full
  # build, the affected families' reference siblings in a partial build, and none when
  # every effective weight is bitwise unchanged. (This fixture produces no
  # partial build; the partial path has its own regression file.)
  expect_identical(serial$modes, many$modes)
  expect_gte(sum(serial$modes == "full"), 2L)
  expect_true(any(serial$modes == "none"))
  for (run in list(serial, many)) {
    expected <- expected_ids(run)
    for (index in seq_along(run$modes)) {
      lines <- run$lines[field(run$lines, "build") == index]
      expect_identical(
        sort(field(lines, "individual_id")),
        sort(expected[[index]]),
        info = paste("build", index, run$modes[[index]])
      )
    }
  }
  expect_true(all(field(many$lines, "n_responsibility") == n_ref_sib))
  expect_true(all(field(many$lines, "n_ref_sibs") == n_ref_sib))
  # A full build hands every task the whole family context; a partial build
  # hands it the affected families only.
  for (index in which(many$modes == "full")) {
    lines <- many$lines[field(many$lines, "build") == index]
    expect_true(all(field(lines, "n_cache_families") == n_family))
    expect_true(all(field(lines, "n_model_families") == n_family))
  }
  for (index in which(many$modes == "partial")) {
    lines <- many$lines[field(many$lines, "build") == index]
    expect_true(all(field(lines, "n_cache_families") ==
                      length(many$affected[[index]])))
    expect_true(all(field(lines, "n_model_families") ==
                      length(many$affected[[index]])))
  }
  # Each build hands every one of its tasks the same responsibility vector, and
  # the parallel builds are the serial builds: same multiset of vectors, same
  # number of tasks each. The vector changes between builds (that is the
  # master-side update), so more than one distinct value is expected.
  expect_gt(length(unique(field(serial$lines, "responsibility"))), 1L)
  expect_identical(
    sort(table(field(many$lines, "responsibility"))),
    sort(table(field(serial$lines, "responsibility")))
  )
  expect_identical(
    .ref_sib_without_run_record(many$result),
    .ref_sib_without_run_record(serial$result)
  )
})

test_that("each round dispatches once, and the update stays in the master", {
  skip_without_fork()
  fx <- .ref_sib_round_fixture()
  n_ref_sib <- nrow(fx$ref_sibs)
  # Five lanes over the round's reference siblings: the split is deliberately uneven
  # (24 reference siblings become 5 + 5 + 5 + 5 + 4), so a merge that assumed equal blocks
  # would fail here. Where this session allows only two lanes the cut comes out
  # even, and the unevenness is left to the wider run (helper-package.R).
  lanes <- test_lanes(5L)
  expected <- parallel::splitIndices(n_ref_sib, min(lanes, n_ref_sib))
  if (lanes >= 3L) {
    expect_gt(length(unique(lengths(expected))), 1L)
  }
  original <- .parallel_fork
  original_scores <- .ref_sib_loo_scores
  dispatches <- list()
  build_modes <- character(0)
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      # The reference-sibling stage is the dispatch whose tasks are reference-sibling positions; the
      # family stage hands out family ids.
      tasks <- jobs[[1L]]$values
      if (is.integer(tasks)) {
        dispatches[[length(dispatches) + 1L]] <<- list(
          lanes = length(jobs),
          sizes = lengths(lapply(jobs, `[[`, "values"))
        )
      }
      original(jobs, fun, jit_level, ...)
    },
    .ref_sib_loo_scores = function(...) {
      out <- original_scores(...)
      build_modes <<- c(build_modes, list(...)$state$last_mode)
      out
    },
    .package = test_pkg_name()
  )
  many <- .ref_sib_run(fx, lanes)

  # One dispatch per full build -- not one per reference sibling, and not one for the
  # whole iteration sequence. A partial build scores the affected families
  # serially, and a build whose effective weights did not move does not score
  # at all, so neither raises a dispatch (design 10.5.8.3).
  full_builds <- sum(build_modes == "full")
  expect_gte(full_builds, 2L)
  expect_length(dispatches, full_builds)
  for (dispatch in dispatches) {
    expect_identical(dispatch$lanes, length(expected))
    expect_identical(dispatch$sizes, lengths(expected))
  }
  # The convergence trace and the damping are the master's, and they are the
  # serial ones.
  serial <- .ref_sib_run(fx, 1L)
  expect_identical(many$convergence, serial$convergence)
  expect_identical(
    .ref_sib_without_run_record(many),
    .ref_sib_without_run_record(serial)
  )
})

test_that("a failing reference sibling stops the call, and the block is named", {
  skip_without_fork()
  fx <- .ref_sib_fixture()
  target <- fx$ref_sibs$individual_id[[7L]]
  original <- .ref_sib_loo_cell
  testthat::local_mocked_bindings(
    .ref_sib_loo_cell = function(ii, ref_sibs, family_ids, responsibility,
                                     weighted_ref_sibs, model, cache,
                                     ref_sib_geno) {
      if (identical(ref_sibs$individual_id[[ii]], target)) {
        stop("reference-sibling-refused: ", target)
      }
      original(ii, ref_sibs, family_ids, responsibility, weighted_ref_sibs,
               model, cache, ref_sib_geno)
    }
  )
  serial <- tryCatch(.ref_sib_run(fx, 1L), error = function(e) e)
  expect_s3_class(serial, "error")
  expect_match(conditionMessage(serial), "reference-sibling-refused: ", fixed = TRUE)
  expect_false(grepl("Block", conditionMessage(serial), fixed = TRUE))

  # Twelve reference siblings over two lanes is 6 + 6, so reference sibling 7 sits in the second
  # block.
  expect_identical(lengths(parallel::splitIndices(12L, 2L)), c(6L, 6L))
  many <- tryCatch(.ref_sib_run(fx, 2L), error = function(e) e)
  expect_s3_class(many, "error")
  expect_match(conditionMessage(many), "Block 2 of 2", fixed = TRUE)
  expect_match(conditionMessage(many), "size 6", fixed = TRUE)
  expect_match(
    conditionMessage(many), paste0("reference-sibling-refused: ", target), fixed = TRUE
  )
})

test_that("a warning inside a reference sibling comes back once, in reference-sibling order", {
  skip_without_fork()
  fx <- .ref_sib_fixture()
  first <- fx$ref_sibs$individual_id[[1L]]
  seventh <- fx$ref_sibs$individual_id[[7L]]
  original <- .ref_sib_loo_cell
  original_scores <- .ref_sib_loo_scores
  scored_rounds <- 0L
  testthat::local_mocked_bindings(
    .ref_sib_loo_scores = function(...) {
      scored_rounds <<- scored_rounds + 1L
      original_scores(...)
    },
    .ref_sib_loo_cell = function(ii, ref_sibs, family_ids, responsibility,
                                     weighted_ref_sibs, model, cache,
                                     ref_sib_geno) {
      id <- ref_sibs$individual_id[[ii]]
      if (identical(id, first)) {
        warning(structure(
          class = c("sibswift_test_ref_sib_warning", "warning", "condition"),
          list(message = "first-reference-sibling-warning", call = NULL)
        ))
      }
      if (identical(id, seventh)) {
        warning(structure(
          class = c("sibswift_test_ref_sib_warning", "warning", "condition"),
          list(message = "seventh-reference-sibling-warning", call = NULL)
        ))
      }
      original(ii, ref_sibs, family_ids, responsibility, weighted_ref_sibs,
               model, cache, ref_sib_geno)
    }
  )
  # The baseline is run with the same injected warnings in place (so the two
  # objects are comparable), with its own copy of them silenced.
  plain <- suppressWarnings(.ref_sib_run(fx, 1L))

  collect <- function(n_cores) {
    seen <- list()
    scored_rounds <<- 0L
    out <- withCallingHandlers(
      .ref_sib_run(fx, n_cores),
      warning = function(w) {
        seen[[length(seen) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    )
    list(result = out, warnings = seen, rounds = scored_rounds)
  }

  for (n_cores in unique(test_lanes(c(1L, 2L, 3L)))) {
    got <- collect(n_cores)
    messages <- vapply(
      got$warnings, conditionMessage, character(1),
      USE.NAMES = FALSE
    )
    classes <- vapply(
      got$warnings,
      function(w) inherits(w, "sibswift_test_ref_sib_warning"),
      logical(1),
      USE.NAMES = FALSE
    )
    # Every scoring round warns once per injected reference sibling. A converged ref_check
    # whose last update leaves the responsibility vector bitwise still reuses
    # that round's scores instead of closing with a second call (design
    # 10.5.8.1), so the number of scoring rounds is recorded rather than
    # assumed. What matters is that each round's warnings come back whole and
    # in reference-sibling order, not that they are merged or dropped.
    expect_identical(
      messages[classes],
      rep(c("first-reference-sibling-warning", "seventh-reference-sibling-warning"), got$rounds),
      info = paste("n_cores =", n_cores)
    )
    expect_gte(got$rounds, 1L)
    expect_identical(sum(!classes), 0L)
    expect_identical(
      .ref_sib_without_run_record(got$result),
      .ref_sib_without_run_record(plain),
      info = paste("n_cores =", n_cores)
    )
  }
})

test_that("more lanes than reference siblings is capped by the reference-sibling count", {
  skip_without_fork()
  # The subject here is a dispatch wider than the task count, so it needs a
  # session whose allowance reaches that width (helper-package.R).
  skip_beyond_core_limit(6L)
  # Six lanes: the four families cannot use more than four, while the
  # twenty-four reference siblings can use all six -- so a record of six is the reference-sibling
  # stage's, and the reference-sibling axis really is the one being split.
  fx <- .ref_sib_round_fixture()
  serial <- .ref_sib_run(fx, 1L)
  wide <- .ref_sib_run(fx, 6L)
  expect_identical(
    .ref_sib_without_run_record(wide), .ref_sib_without_run_record(serial)
  )
  expect_identical(wide$params$n_cores, 6L)
  expect_identical(wide$params$n_cores_requested, 6L)

  # Fewer reference siblings than lanes is capped by the reference-sibling count, not an error.
  two <- .ref_sib_fixture(n_families = 2L, n_ref_sibs_per_family = 2L)
  serial_two <- .ref_sib_run(two, 1L)
  wide_two <- .ref_sib_run(two, 8L)
  expect_identical(
    .ref_sib_without_run_record(wide_two),
    .ref_sib_without_run_record(serial_two)
  )
  expect_identical(wide_two$params$n_cores, 4L)
  expect_identical(wide_two$params$n_cores_requested, 8L)
})

test_that("one reference sibling is one lane, and no fork is made for it", {
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("a single reference sibling is not worth a fork")
    }
  )
  one <- .ref_sib_fixture(n_families = 1L, n_ref_sibs_per_family = 1L)
  serial <- .ref_sib_run(one, 1L)
  wide <- .ref_sib_run(one, 4L)
  expect_identical(
    .ref_sib_without_run_record(wide), .ref_sib_without_run_record(serial)
  )
  expect_identical(wide$params$n_cores, 1L)
  expect_identical(wide$params$n_cores_requested, 4L)
  expect_identical(forked, 0L)
})

test_that("the merge checks the reference-sibling and family axes before writing", {
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = c("F1", "F1"),
    stringsAsFactors = FALSE
  )
  family_ids <- c("F1", "F2")
  log_bf <- stats::setNames(c(1.5, NA_real_), family_ids)
  effective <- stats::setNames(c(10L, 0L), family_ids)
  piece <- function(id, log_bf, effective, peer = 0L, parent = 0L) {
    list(
      individual_id = id, log_bf = log_bf, effective = effective,
      peer_count = peer, parent_count = parent
    )
  }

  merged <- .merge_ref_sib_loo(
    list(piece("A1", log_bf, effective, 1L, 2L), piece("A2", log_bf, effective)),
    ref_sibs, family_ids
  )
  expect_identical(rownames(merged$log_bf_matrix), c("A1", "A2"))
  expect_identical(colnames(merged$log_bf_matrix), family_ids)
  expect_identical(merged$log_bf_matrix[1L, ], log_bf)
  expect_identical(merged$effective_marker_count[1L, ], effective)
  expect_identical(merged$peer_count, c(1L, 0L))
  expect_identical(merged$parent_count, c(2L, 0L))
  # The `NA` the serial path puts in an undecidable cell stays an `NA`, in the
  # same family, and the evidence count stays an integer.
  expect_identical(merged$log_bf_matrix[[1L, 2L]], NA_real_)
  expect_type(merged$effective_marker_count, "integer")

  misplaced <- list(piece("A2", log_bf, effective), piece("A2", log_bf, effective))
  expect_error(
    .merge_ref_sib_loo(misplaced, ref_sibs, family_ids),
    "lost track at reference sibling 1 of 2",
    fixed = TRUE
  )
  missing_piece <- list(NULL, piece("A2", log_bf, effective))
  expect_error(
    .merge_ref_sib_loo(missing_piece, ref_sibs, family_ids),
    "lost track at reference sibling 1 of 2",
    fixed = TRUE
  )
  wrong_families <- piece(
    "A1", stats::setNames(c(1.5, 2.5), c("F1", "F9")), effective
  )
  expect_error(
    .merge_ref_sib_loo(list(wrong_families, piece("A2", log_bf, effective)),
                           ref_sibs, family_ids),
    "does not carry this round's families",
    fixed = TRUE
  )
  short_row <- piece("A1", stats::setNames(1.5, "F1"), effective)
  expect_error(
    .merge_ref_sib_loo(list(short_row, piece("A2", log_bf, effective)),
                           ref_sibs, family_ids),
    "does not carry this round's families",
    fixed = TRUE
  )
  # Payload type and shape (design §10.5.5 item 2): when column names match but
  # types do not, the assignment above does not fail -- the whole row is written
  # in another type, and the result does not show that this piece differs from
  # the others.
  fractional <- piece("A1", log_bf, effective + 0.5)
  expect_error(
    .merge_ref_sib_loo(list(fractional, piece("A2", log_bf, effective)),
                           ref_sibs, family_ids),
    "shape they are built in",
    fixed = TRUE
  )
  # Injection from the review: the evidence count is 2.5 (a fractional number),
  # stopped here.
  half_count <- piece("A1", log_bf, effective, peer = 2.5)
  expect_error(
    .merge_ref_sib_loo(list(half_count, piece("A2", log_bf, effective)),
                           ref_sibs, family_ids),
    "shape they are built in",
    fixed = TRUE
  )
  # The count is NA: the shape matches (one integer scalar), but it is not a
  # known number.
  unknown_count <- piece("A1", log_bf, effective, parent = NA_integer_)
  expect_error(
    .merge_ref_sib_loo(list(unknown_count, piece("A2", log_bf, effective)),
                           ref_sibs, family_ids),
    "unknown evidence count",
    fixed = TRUE
  )
})

test_that("both reference-sibling ref_check runs receive the lane count, round by round", {
  skip_without_fork()
  fx <- .ref_sib_parent_error_fixture()
  original_run <- .run_ref_sib_check
  original_scores <- .ref_sib_loo_scores
  original_reuse <- .reuse_final_scores
  seen <- list()
  testthat::local_mocked_bindings(
    .reuse_final_scores = function(...) {
      decision <- do.call(original_reuse, list(...))
      seen$reused <<- c(seen$reused, decision)
      decision
    },
    .run_ref_sib_check = function(...) {
      dots <- list(...)
      seen$runs <<- c(seen$runs, dots$n_cores)
      out <- do.call(original_run, dots)
      seen$iterations <<- c(seen$iterations, out$convergence$iterations)
      out
    },
    .ref_sib_loo_scores = function(...) {
      dots <- list(...)
      seen$rounds <<- c(seen$rounds, dots$n_cores)
      do.call(original_scores, dots)
    }
  )
  serial <- .ref_sib_run(fx, 1L)
  # Two reference-sibling checks: the parent-conditioned rerun happens because two
  # families carry parent records the reference check cannot verify. Each scores once per
  # loop round, plus once to close when the last update moved the
  # responsibility vector; when that update is bitwise still the closing call
  # is reused and does not happen (design 10.5.8.1). Every call that does
  # happen gets the lane count down.
  expect_identical(seen$runs, c(1L, 1L))
  expect_true(all(seen$rounds == 1L))
  expect_length(seen$rounds, sum(seen$iterations) + sum(!seen$reused))
  seen <- list()

  many <- .ref_sib_run(fx, 2L)
  expect_identical(seen$runs, c(2L, 2L))
  expect_true(all(seen$rounds == 2L))
  expect_length(seen$rounds, sum(seen$iterations) + sum(!seen$reused))
  expect_identical(
    .ref_sib_without_run_record(many), .ref_sib_without_run_record(serial)
  )
})

test_that("the permutation rerun stays one lane and keeps the outer record", {
  skip_without_fork()
  fx <- .ref_sib_fixture()
  ref_sib <- fx$ref_sibs$individual_id[[1L]]
  other <- setdiff(
    unique(fx$ref_sibs$family_id), fx$ref_sibs$family_id[[1L]]
  )[[1L]]
  testthat::local_mocked_bindings(
    .ref_sib_permutation_plan = function(component_ambiguity,
                                             conditioned_ref_sib_check) {
      data.frame(
        individual_id = ref_sib,
        from_family = fx$ref_sibs$family_id[[1L]],
        to_family = other,
        recorded_family_log_bf = 0,
        suggested_family_log_bf = 5,
        recorded_family_posterior = 0.01,
        effective_marker_count = 100L,
        stringsAsFactors = FALSE
      )
    }
  )
  serial <- .ref_sib_run(fx, 1L, apply_permutation = TRUE)
  many <- .ref_sib_run(fx, 2L, apply_permutation = TRUE)
  expect_true(isTRUE(many$permutation_applied))
  expect_false(is.null(many$permutation_map))
  expect_identical(many$params$n_cores, 2L)
  expect_identical(many$params$n_cores_requested, 2L)
  expect_identical(
    .ref_sib_without_run_record(many), .ref_sib_without_run_record(serial)
  )
})
