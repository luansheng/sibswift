# ============================================================================
# test-parallel-scoring.R -- stage three of the optional parallelism (design
# sibswift-X section 10.5, implementation order step 3): per-individual scoring,
# `.score_tests()` inside `R/predictive_likelihood.R`.
#
# The dispatch machinery itself is exercised in test-parallel.R and the reference check
# stages in test-parallel-check-family.R / test-parallel-check-ref-sib.R. This file is about
# the loop wired here: that the task axis is the test individual, that the
# family-side tables are built once in the master and read whole by every block,
# that the merged matrices are the serial matrices field for field and NA for
# NA, that a block is asked to score its rows in one call rather than one call
# per row, and that failures and warnings still name the block they came from.
#
# It also pins the scope the design writes down (section 10.5.3): the split sits
# on the pure-R scoring arm only. The whole-matrix compiled arm returns from
# `.family_predictive_scores()` without ever entering `.score_tests()`,
# so on a default installation (`backend = "cpp"`, kernel compiled) the lane
# count does not reach this stage at all -- asserted here rather than left to
# the documentation.
#
# The inner block kernel (`sibswift.score_backend`, a different switch from the
# outer `backend`) sits *inside* the piece, below the split, so the fixture pins
# it explicitly: with it on, the split has to be just as exact, and leaving the
# choice to the environment would make these tests mean different things on
# different installations.
# ============================================================================

.scoring_fixture <- function(n_families = 6L, n_snps = 400L,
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
    # Every simulated individual, reference siblings included: this is the row axis of the
    # scoring kernel, and `assign_families()` is tested separately below.
    test_ids = names(sim$true_labels),
    assign_ids = setdiff(names(sim$true_labels), sim$ref_sibs$individual_id)
  )
}

# The pure-R arm is the one this stage lives on (design section 10.5.3), so the
# fixture drives it explicitly rather than relying on what the default resolves to.
.score_fixture <- function(fx, n_cores = 1L, backend = "R", inner = "R", ...) {
  old <- options(sibswift.score_backend = inner)
  on.exit(options(old), add = TRUE)
  .family_predictive_scores(
    genotype = fx$genotype,
    parents = fx$parents,
    ref_sibs = fx$ref_sibs,
    test_ids = fx$test_ids,
    error_rate = 0.001,
    ref_sib_contamination = 0.01,
    backend = backend,
    n_cores = n_cores,
    ...
  )
}

# The family-side tables of one scoring call, in the shapes the model builds
# them: (family, marker, genotype) probability tables with the family axis
# named, the two per-family evidence masks, and the background table. Used where
# the split is under test and the values are not -- the two edge cases below
# read none of them, and say so.
.scoring_tables <- function(n_family = 2L, n_marker = 3L) {
  table <- array(
    0.25, dim = c(n_family, n_marker, 3L),
    dimnames = list(paste0("F", seq_len(n_family)), NULL, NULL)
  )
  list(
    family_ids = paste0("F", seq_len(n_family)),
    predictive_obs = table,
    paternal_half_sib_obs = table,
    maternal_half_sib_obs = table,
    background_obs = matrix(0.25, nrow = n_marker, ncol = 4L),
    informative = matrix(FALSE, n_family, n_marker),
    relationship_informative = matrix(FALSE, n_family, n_marker)
  )
}

# A recorder whose records survive the fork: each call writes its own file, so
# nothing depends on several processes agreeing on one file offset.
.scoring_recorder <- function(dir) {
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

.scoring_fields <- function(dir) {
  files <- list.files(dir, full.names = TRUE)
  lines <- unlist(lapply(files, readLines), use.names = FALSE)
  lapply(lines, function(line) {
    fields <- strsplit(line, "|", fixed = TRUE)[[1L]]
    stats::setNames(
      lapply(fields, function(f) sub("^[^=]*=", "", f)),
      sub("=.*$", "", fields)
    )
  })
}

# In block order, which is the order the blocks cover the rows in -- never the
# order the files happened to be listed in.
.scoring_block_rows <- function(dir) {
  records <- .scoring_fields(dir)
  rows <- lapply(records, function(r) {
    as.integer(strsplit(r$rows, ",", fixed = TRUE)[[1L]])
  })
  rows[order(vapply(rows, min, integer(1)))]
}

test_that("without a lane request the scoring stage keeps the original path", {
  fx <- .scoring_fixture()
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("the serial path must not fork")
    }
  )
  set.seed(1L)
  before <- .Random.seed
  default <- .score_fixture(fx)
  expect_identical(.Random.seed, before)
  explicit <- .score_fixture(fx, 1L)
  expect_identical(.Random.seed, before)
  expect_identical(forked, 0L)
  # The default and `n_cores = 1L` are one call, and neither reaches the merge.
  expect_identical(default, explicit)
})

test_that("the scored matrices are the serial matrices at every lane count", {
  skip_without_fork()
  fx <- .scoring_fixture()
  n_test <- length(fx$test_ids)
  lane_counts <- unique(c(
    1L, test_lanes(c(2L, 3L, 5L, n_test), tasks = n_test)
  ))
  # 44 test individuals over 5 lanes cut 9 + 9 + 8 + 9 + 9: deliberately uneven,
  # so a merge that assumed equal blocks fails here. Five lanes is more than the
  # check environment allows, where the sweep below stops at the two it permits
  # (helper-package.R).
  expect_gt(
    length(unique(lengths(parallel::splitIndices(n_test, 5L)))),
    1L
  )
  runs <- lapply(lane_counts, function(n_cores) .score_fixture(fx, n_cores))
  serial <- .scoring_surface(runs[[1L]])
  for (i in seq_along(lane_counts)[-1L]) {
    expect_identical(
      .scoring_surface(runs[[i]]),
      serial,
      info = paste("n_cores =", lane_counts[[i]])
    )
  }
  # Row and column axes survive the merge in their original order, read off the
  # widest lane count this session ran.
  many <- runs[[length(runs)]]
  expect_identical(rownames(many$log_bf_matrix), fx$test_ids)
  expect_identical(
    colnames(many$effective_marker_count),
    unique(as.character(fx$parents$family_id))
  )
  expect_identical(typeof(many$log_bf_matrix), "double")
  expect_identical(typeof(many$relationship_effective_marker_count), "integer")
  expect_identical(names(many$background_loglik), fx$test_ids)
})

test_that("the same split is exact with the compiled inner kernel", {
  skip_without_fork()
  skip_if_not(
    is.loaded("score_tests_block_cpp", PACKAGE = test_pkg_name()),
    "this installation has no compiled block-scoring kernel"
  )
  fx <- .scoring_fixture()
  r_arm <- .score_fixture(fx, 1L)
  serial <- .score_fixture(fx, 1L, inner = "cpp")
  many <- .score_fixture(fx, test_lanes(3L), inner = "cpp")
  # The two inner kernels are two implementations of one likelihood, not two
  # definitions; this file makes no claim about them agreeing bit for bit.
  expect_equal(
    .scoring_surface(many)$log_bf_matrix,
    .scoring_surface(serial)$log_bf_matrix,
    tolerance = 1e-10
  )
  # What it does claim: lanes change nothing inside the inner arm.
  expect_identical(.scoring_surface(many), .scoring_surface(serial))
  expect_identical(
    r_arm$effective_marker_count,
    serial$effective_marker_count
  )
})

test_that("a test individual with no call at all stays NA, in every block", {
  skip_without_fork()
  fx <- .scoring_fixture()
  blank <- fx$test_ids[[4L]]
  fx$genotype[blank, ] <- NA_integer_
  serial <- .score_fixture(fx, 1L)
  many <- .score_fixture(fx, test_lanes(3L))
  expect_identical(.scoring_surface(many), .scoring_surface(serial))
  for (field in c(
    "log_bf_matrix", "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix", "maternal_half_sib_loglik_matrix"
  )) {
    expect_true(all(is.na(many[[field]][blank, ])), info = field)
    expect_false(anyNA(many[[field]][-4L, ]), info = field)
  }
  expect_true(is.na(many$background_loglik[[blank]]))
  expect_false(anyNA(many$background_loglik[-4L]))
})

test_that("the row axis is split, and each block is scored in one call", {
  skip_without_fork()
  fx <- .scoring_fixture()
  n_test <- length(fx$test_ids)
  n_family <- length(unique(fx$parents$family_id))
  n_marker <- ncol(fx$genotype)
  lanes <- test_lanes(5L)
  expected <- parallel::splitIndices(n_test, lanes)
  original <- .score_tests_piece

  collect <- function(n_cores) {
    dir <- tempfile("scoring-blocks-")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    record <- .scoring_recorder(dir)
    testthat::local_mocked_bindings(
      .score_tests_piece = function(rows, ...) {
        dots <- list(...)
        record(
          rows = rows,
          family_tables = paste(dim(dots$predictive_obs), collapse = "x"),
          informative = paste(dim(dots$informative), collapse = "x"),
          background = paste(dim(dots$background_obs), collapse = "x"),
          backend = dots$score_backend
        )
        original(rows = rows, ...)
      }
    )
    result <- .score_fixture(fx, n_cores)
    # Read the records while the directory is still there: it is unlinked on the
    # way out of this helper.
    list(
      result = result,
      fields = .scoring_fields(dir),
      rows = .scoring_block_rows(dir)
    )
  }

  serial <- collect(1L)
  many <- collect(lanes)

  # One call for the whole set when there is one lane, one call per block when
  # there are several -- never one call per individual.
  expect_length(serial$fields, 1L)
  expect_identical(serial$rows, list(seq_len(n_test)))
  blocks <- many$rows
  expect_length(blocks, length(expected))
  expect_identical(blocks, unname(expected))
  # Every block scored its rows against the complete family-side tables -- all
  # families, all markers -- with the inner backend decided in the master.
  for (fields in many$fields) {
    # `predictive_obs` is family x marker x genotype value; the first two axes
    # are what a block must not narrow.
    expect_identical(
      as.integer(strsplit(fields$family_tables, "x", fixed = TRUE)[[1L]])[1:2],
      c(n_family, n_marker)
    )
    expect_identical(
      fields$informative,
      paste(c(n_family, n_marker), collapse = "x")
    )
    expect_identical(fields$backend, "R")
  }
  expect_identical(
    .scoring_surface(many$result),
    .scoring_surface(serial$result)
  )
})

test_that("the family models are built once, in the master, whatever the lanes", {
  skip_without_fork()
  fx <- .scoring_fixture()
  dir <- tempfile("scoring-models-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  record <- .scoring_recorder(dir)
  original <- .build_family_models
  testthat::local_mocked_bindings(
    .build_family_models = function(...) {
      record(pid = Sys.getpid())
      original(...)
    }
  )
  serial <- .score_fixture(fx, 1L)
  many <- .score_fixture(fx, test_lanes(4L))
  # One build per call, and always in the calling process: a worker inherits the
  # mock through the fork, so a rebuild in one would leave its own file behind
  # (design section 10.5.3, the duplicated build cost).
  records <- .scoring_fields(dir)
  expect_length(records, 2L)
  expect_identical(
    unique(vapply(records, function(r) r$pid, character(1))),
    as.character(Sys.getpid())
  )
  expect_identical(
    .scoring_surface(many),
    .scoring_surface(serial)
  )
})

test_that("a lane count above the test count is capped by the test count", {
  skip_without_fork()
  fx <- .scoring_fixture(n_families = 2L, n_snps = 200L,
                         n_offspring_per_family = 2L, n_unknown = 1L)
  n_test <- length(fx$test_ids)
  expect_gt(n_test, 1L)
  # The request is capped by the task count, so the dispatch forks `n_test`
  # workers whatever is asked for: a session allowed fewer than that cannot run
  # this test at all (helper-package.R).
  skip_beyond_core_limit(n_test)
  jobs_seen <- list()
  original <- .parallel_fork
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      jobs_seen[[length(jobs_seen) + 1L]] <<- jobs
      original(jobs, fun, jit_level, ...)
    }
  )
  many <- .score_fixture(fx, 20L)
  expect_length(jobs_seen, 1L)
  expect_identical(length(jobs_seen[[1L]]), n_test)
  expect_identical(
    unlist(lapply(jobs_seen[[1L]], function(job) job$values[[1L]])),
    seq_len(n_test)
  )
  expect_identical(.scoring_surface(many), .scoring_surface(.score_fixture(fx)))
})

test_that("one test individual is one lane, and no fork is made for it", {
  fx <- .scoring_fixture(n_families = 2L, n_snps = 200L,
                         n_offspring_per_family = 2L, n_unknown = 0L)
  one_id <- fx$test_ids[[1L]]
  single_fx <- list(
    genotype = fx$genotype, parents = fx$parents, ref_sibs = fx$ref_sibs,
    test_ids = one_id
  )
  single <- .score_fixture(single_fx, 4L)
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("one individual must not fork")
    }
  )
  one <- .score_fixture(single_fx, 4L)
  expect_identical(forked, 0L)
  expect_identical(one, single)
  expect_identical(rownames(one$log_bf_matrix), one_id)
})

test_that("no test individual is no work: the stage stays serial and keeps its shape", {
  # The entry asks for at least one test individual, so the empty axis is
  # exercised on the scoring entry itself. The family-side tables are read only
  # inside the per-individual loop, which does not run here; they are passed
  # with the shapes the model gives them so the call is the real one.
  tables <- .scoring_tables()
  empty <- matrix(
    0L, nrow = 0L, ncol = 3L,
    dimnames = list(character(0), paste0("m", 1:3))
  )
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("an empty task axis must not fork")
    }
  )
  old <- options(sibswift.score_backend = "R")
  on.exit(options(old), add = TRUE)

  one <- .score_tests(empty, tables$predictive_obs,
                           tables$paternal_half_sib_obs,
                           tables$maternal_half_sib_obs, tables$background_obs,
                           tables$informative, tables$relationship_informative,
                           n_cores = 1L)
  many <- .score_tests(empty, tables$predictive_obs,
                            tables$paternal_half_sib_obs,
                            tables$maternal_half_sib_obs, tables$background_obs,
                            tables$informative, tables$relationship_informative,
                            n_cores = 4L)
  expect_identical(forked, 0L)
  expect_identical(one, many)
  for (name in c("log_bf", "predictive_loglik", "paternal_half_sib_loglik",
                 "maternal_half_sib_loglik", "effective",
                 "relationship_effective")) {
    expect_identical(dim(one[[name]]), c(0L, 2L), info = name)
    expect_identical(colnames(one[[name]]), tables$family_ids, info = name)
    # R keeps an empty axis as no dimnames at all, here as in the serial path.
    expect_null(rownames(one[[name]]), info = name)
  }
  expect_identical(one$background_loglik, numeric(0))
})

test_that("the scoring split refuses to nest inside a worker", {
  skip_without_fork()
  # Design 10.5.5 item 7 names this entry by hand: the reference check runs scoring inside
  # its own workers, and a second round of processes started from there is what
  # the check exists to stop. The marker is set on the fork, so this runs the
  # call in a worker rather than faking the flag.
  tables <- .scoring_tables()
  test_genotype <- matrix(
    1L, nrow = 4L, ncol = 3L,
    dimnames = list(paste0("T", 1:4), paste0("m", 1:3))
  )
  score <- function(n_cores) {
    .score_tests(test_genotype, tables$predictive_obs,
                      tables$paternal_half_sib_obs,
                      tables$maternal_half_sib_obs, tables$background_obs,
                      tables$informative, tables$relationship_informative,
                      n_cores = n_cores)
  }
  old <- options(sibswift.score_backend = "R")
  on.exit(options(old), add = TRUE)

  inside <- .parallel_map(1:2, function(i) {
    refused <- tryCatch(score(2L), error = function(e) conditionMessage(e))
    # `n_cores = 1L` is how the package pins its own inner calls, and one lane
    # inside a worker stays allowed -- that is the reference check's own scoring call.
    allowed <- score(1L)
    list(refused = refused, allowed = dim(allowed$log_bf))
  }, 2L)
  for (piece in inside) {
    expect_match(piece$refused, "cannot run in parallel")
    expect_identical(piece$allowed, c(4L, 2L))
  }
})

test_that("a failing block stops the call, and the block is named", {
  skip_without_fork()
  fx <- .scoring_fixture()
  n_test <- length(fx$test_ids)
  position <- 30L
  target <- fx$test_ids[[position]]
  original <- .score_tests_piece
  testthat::local_mocked_bindings(
    .score_tests_piece = function(rows, ...) {
      if (target %in% rownames(list(...)$test_genotype)[rows]) {
        stop("individual-refused: ", target)
      }
      original(rows = rows, ...)
    }
  )
  serial <- tryCatch(.score_fixture(fx, 1L), error = function(e) e)
  expect_s3_class(serial, "error")
  expect_match(conditionMessage(serial), "individual-refused: ", fixed = TRUE)
  expect_false(grepl("Block", conditionMessage(serial), fixed = TRUE))

  # Individual 30 sits in the second of two blocks, and the error says so along
  # with how many individuals that block was carrying.
  blocks <- parallel::splitIndices(n_test, 2L)
  which_block <- which(vapply(blocks, function(b) position %in% b, logical(1)))
  expect_identical(which_block, 2L)
  many <- tryCatch(.score_fixture(fx, 2L), error = function(e) e)
  expect_s3_class(many, "error")
  expect_match(
    conditionMessage(many),
    paste0(
      "Block ", which_block, " of 2 (size ", length(blocks[[which_block]]),
      ") failed."
    ),
    fixed = TRUE
  )
  expect_match(
    conditionMessage(many),
    paste0("individual-refused: ", target),
    fixed = TRUE
  )
})

test_that("a warning inside a block comes back with its content and class", {
  skip_without_fork()
  fx <- .scoring_fixture()
  n_test <- length(fx$test_ids)
  serial <- .scoring_surface(.score_fixture(fx))
  original <- .score_tests_piece
  testthat::local_mocked_bindings(
    .score_tests_piece = function(rows, ...) {
      warning(structure(
        class = c("sibswift_test_warning", "warning", "condition"),
        list(message = paste0("block starting at ", min(rows)), call = NULL)
      ))
      original(rows = rows, ...)
    }
  )
  lanes <- test_lanes(3L)
  seen <- list()
  result <- withCallingHandlers(
    .score_fixture(fx, lanes),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  blocks <- parallel::splitIndices(n_test, lanes)
  expect_length(seen, length(blocks))
  expect_identical(
    vapply(seen, conditionMessage, character(1)),
    paste0("block starting at ", vapply(blocks, min, integer(1)))
  )
  expect_true(all(vapply(
    seen, function(w) "sibswift_test_warning" %in% class(w), logical(1)
  )))
  # The warning did not disturb the values that came back with it.
  expect_identical(.scoring_surface(result), serial)
})

test_that("the compiled arm never reaches the split, whatever the lanes", {
  skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "this installation has no compiled posterior-predictive kernel"
  )
  fx <- .scoring_fixture()
  testthat::local_mocked_bindings(
    .score_tests = function(...) {
      stop("the compiled arm must not enter .score_tests()")
    }
  )
  one <- .score_fixture(fx, 1L, backend = "cpp")
  four <- .score_fixture(fx, 4L, backend = "cpp")
  expect_identical(one$backend_used, "cpp")
  # Same call, same values: the lane count is a request this arm has no stage to
  # spend, and asking for it is not an error there (design section 10.5.3).
  expect_identical(one, four)
})

test_that("the merge checks both axes before it writes a row", {
  fx <- .scoring_fixture(n_families = 3L, n_snps = 200L,
                         n_offspring_per_family = 2L, n_unknown = 0L)
  scored <- .score_fixture(fx)
  n_test <- length(fx$test_ids)
  test_ids <- fx$test_ids
  family_ids <- colnames(scored$log_bf_matrix)
  piece <- function(rows) {
    list(
      log_bf = scored$log_bf_matrix[rows, , drop = FALSE],
      predictive_loglik = scored$predictive_loglik_matrix[rows, , drop = FALSE],
      paternal_half_sib_loglik =
        scored$paternal_half_sib_loglik_matrix[rows, , drop = FALSE],
      maternal_half_sib_loglik =
        scored$maternal_half_sib_loglik_matrix[rows, , drop = FALSE],
      effective = scored$effective_marker_count[rows, , drop = FALSE],
      relationship_effective =
        scored$relationship_effective_marker_count[rows, , drop = FALSE],
      background_loglik = scored$background_loglik[rows]
    )
  }
  half <- n_test %/% 2L
  second <- (half + 1L):n_test
  # The merge returns the piece names, which are the inner names of one scoring
  # result; the comparison is against those fields of the serial result.
  expect_identical(
    .merge_score_tests(
      list(piece(seq_len(half)), piece(second)), test_ids, family_ids
    ),
    list(
      log_bf = scored$log_bf_matrix,
      predictive_loglik = scored$predictive_loglik_matrix,
      paternal_half_sib_loglik = scored$paternal_half_sib_loglik_matrix,
      maternal_half_sib_loglik = scored$maternal_half_sib_loglik_matrix,
      effective = scored$effective_marker_count,
      relationship_effective = scored$relationship_effective_marker_count,
      background_loglik = scored$background_loglik
    )
  )
  refused <- function(pieces) {
    expect_error(.merge_score_tests(pieces, test_ids, family_ids))
  }

  # Rows swapped between blocks: the names only line up with the two spans if
  # the blocks are handed over in their original order.
  refused(list(piece(second), piece(seq_len(half))))
  # A gap: block two skips the row block one stopped short of.
  refused(list(piece(seq_len(half - 1L)), piece(second)))
  # A duplicate: block two starts on the row block one ended on.
  refused(list(piece(seq_len(half)), piece(half:n_test)))
  # A block missing altogether: the covered rows stop short.
  expect_error(
    .merge_score_tests(list(piece(seq_len(half))), test_ids, family_ids),
    "cover"
  )
  # One row too many: the second block runs past the last test individual.
  expect_error(
    .merge_score_tests(
      list(piece(seq_len(n_test)), piece(1L)), test_ids, family_ids
    ),
    "past the"
  )
  # A block carrying only part of the family axis is never folded in silently.
  narrow <- piece(seq_len(half))
  narrow$log_bf <- narrow$log_bf[, seq_len(ncol(narrow$log_bf) - 1L), drop = FALSE]
  refused(list(narrow, piece(second)))
  # A block whose integer matrix came back as double.
  retyped <- piece(seq_len(half))
  retyped$effective <- matrix(
    as.double(retyped$effective),
    nrow = nrow(retyped$effective),
    dimnames = dimnames(retyped$effective)
  )
  refused(list(retyped, piece(second)))
  # A block that lost one of its six matrices.
  incomplete <- piece(seq_len(half))
  incomplete$maternal_half_sib_loglik <- NULL
  refused(list(incomplete, piece(second)))
})

test_that("an assignment hands the lane count to the scoring stage", {
  skip_without_fork()
  fx <- .scoring_fixture(n_families = 4L, n_snps = 300L,
                         n_offspring_per_family = 3L, n_unknown = 1L)
  lanes <- test_lanes(3L)
  original <- .family_predictive_scores
  seen <- integer(0)
  testthat::local_mocked_bindings(
    .family_predictive_scores = function(...) {
      dots <- list(...)
      seen <<- c(seen, dots$n_cores)
      expect_identical(length(dots$test_ids), length(fx$assign_ids))
      original(...)
    }
  )
  result <- suppressMessages(assign_families(
    genotype = fx$genotype, parents = fx$parents, ref_sibs = fx$ref_sibs,
    test_ids = fx$assign_ids, backend = "R",
    n_cores = lanes
  ))
  expect_length(seen, 1L)
  expect_identical(seen, lanes)
  expect_identical(result$params$n_cores, lanes)
  expect_identical(result$params$n_cores_requested, lanes)
})

test_that("every scoring call site forwards its lane count", {
  # The latent setup only runs when the candidate layer produced nodes. Read
  # forwarding from the call itself while the main Static path is exercised above.
  scoring_calls <- function(fn) {
    found <- list()
    walk <- function(node) {
      if (!is.call(node)) {
        return(invisible(NULL))
      }
      if (identical(node[[1L]], quote(.family_predictive_scores))) {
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
  for (site in list(
    assign_families = assign_families,
    .assign_latent_setup = .assign_latent_setup
  )) {
    calls <- scoring_calls(site)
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

test_that("an assignment is the serial assignment, run record aside", {
  skip_without_fork()
  fx <- .scoring_fixture(n_families = 4L, n_snps = 300L,
                         n_offspring_per_family = 3L, n_unknown = 1L)
  run <- function(n_cores) {
    suppressMessages(assign_families(
      genotype = fx$genotype, parents = fx$parents, ref_sibs = fx$ref_sibs,
      test_ids = fx$assign_ids, backend = "R",
      n_cores = n_cores
    ))
  }
  lanes <- test_lanes(3L)
  serial <- run(1L)
  many <- run(lanes)
  expect_identical(many$params$n_cores, lanes)
  expect_identical(many$params$n_cores_requested, lanes)
  expect_identical(serial$params$n_cores, 1L)
  # The outer record, the reference check's own record, and the per-run native
  # call counters are the intended differences. Forked workers keep their own
  # counters, so the parent process legitimately reports fewer calls than a
  # serial run; every result field remains identical.
  many$params$n_cores <- 1L
  many$params$n_cores_requested <- 1L
  many$reference_check$params$n_cores <- 1L
  many$reference_check$params$n_cores_requested <- 1L
  many <- strip_native_call_counts(many)
  serial <- strip_native_call_counts(serial)
  expect_identical(many, serial)
})
