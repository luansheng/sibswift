testthat::skip_on_cran()
# ============================================================================
# test-parallel-ref_check-family.R -- stage one of the optional parallelism (design
# sibswift-X section 10.5, implementation order step 1): the family-level parent
# ref_check and the family-level sibling-bundle ref_check inside
# `check_reference_records()`.
#
# The dispatch itself is exercised in test-parallel.R. This file is about the
# two loops that were wired to it: that the family axis is what gets split, that
# the context each task needs travels with it whole, that the merged object is
# the serial object, and that failures and warnings still name the family they
# came from.
# ============================================================================

.check_family_fixture <- function(n_families = 4L, n_snps = 300L,
                                  n_ref_sibs_per_family = 3L,
                                  seed = 4242L) {
  sim <- simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = n_ref_sibs_per_family,
    n_unknown = 0L,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  )
  list(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$ref_sibs)
}

.check_run <- function(fx, n_cores = 1L, ...) {
  suppressMessages(check_reference_records(
    fx$genotype, fx$parents, fx$ref_sibs,
    n_cores = n_cores, ...
  ))
}

# The two run-record fields are the only intended difference between lane
# counts; everything else in the object has to match.
.check_without_run_record <- function(x) {
  x$params$n_cores <- NULL
  x$params$n_cores_requested <- NULL
  x
}

# A recorder that survives the fork: each call appends its own file, so nothing
# depends on two processes agreeing on one file offset.
.check_recorder <- function(dir) {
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

.check_record_lines <- function(dir) {
  files <- list.files(dir, full.names = TRUE)
  sort(unlist(lapply(files, readLines), use.names = FALSE))
}

test_that("without a lane request the family ref_check keeps the original path", {
  fx <- .check_family_fixture()
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("the serial path must not fork")
    }
  )
  default <- .check_run(fx)
  explicit <- .check_run(fx, 1L)
  expect_identical(forked, 0L)
  expect_identical(default, explicit)
  expect_identical(default$params$n_cores, 1L)
  expect_identical(default$params$n_cores_requested, 1L)
})

test_that("the whole ref_check object is identical at every lane count", {
  fx <- .check_family_fixture()
  lane_counts <- unique(c(1L, test_lanes(c(2L, 3L, 4L, 9L))))
  runs <- lapply(lane_counts, function(n_cores) .check_run(fx, n_cores))
  serial <- runs[[1L]]
  for (i in seq_along(lane_counts)[-1L]) {
    expect_identical(
      .check_without_run_record(runs[[i]]),
      .check_without_run_record(serial),
      info = paste("n_cores =", lane_counts[[i]])
    )
  }

  # The objects the family loops produce, named one by one, so a reader can see
  # the design's regression list is covered and not just hidden behind the
  # whole-object comparison. Read off the widest lane count this session ran.
  many <- runs[[length(runs)]]
  for (field in c("families", "bundles", "parents", "checked_parents",
                  "checked_ref_sibs", "component_ambiguity",
                  "provisional_parent_pairs", "ref_sibs", "permutation_applied",
                  "convergence", "contract")) {
    expect_identical(many[[field]], serial[[field]], info = field)
  }

  # Every family appears exactly once, in the family order the serial path
  # produced -- the merge is positional and must not reorder or duplicate.
  family_ids <- names(.normalize_parents(fx$parents, fx$genotype))
  expect_length(family_ids, 4L)
  expect_identical(names(many$checked_parents), family_ids)
  expect_identical(sort(unique(many$families$family_id)), sort(family_ids))
  expect_identical(anyDuplicated(many$families$family_id), 0L)
  expect_identical(nrow(many$families), nrow(serial$families))
  expect_identical(nrow(many$bundles), nrow(serial$bundles))
})

test_that("the run record reports the lanes this call actually used", {
  skip_without_fork()
  fx <- .check_family_fixture()
  lanes <- test_lanes(9L)
  expect_identical(.check_run(fx, 1L)$params$n_cores, 1L)
  expect_identical(.check_run(fx, lanes)$params$n_cores, lanes)
  # The record is the widest dispatch of the whole call, and the reference-sibling stage
  # is the wider one here: twelve reference siblings can use nine lanes even though the
  # four families cannot use more than four -- nine where this session may run
  # nine, and the session's own allowance otherwise (helper-package.R).
  wide <- .check_run(fx, lanes)
  expect_identical(nrow(fx$ref_sibs), 12L)
  expect_identical(wide$params$n_cores, lanes)
  expect_identical(wide$params$n_cores_requested, lanes)

  # One reference sibling per family holds the reference-sibling stage at the family count, so what
  # caps the call at four lanes is the task count itself, not an error.
  capped <- .check_run(.check_family_fixture(n_ref_sibs_per_family = 1L), lanes)
  expect_identical(capped$params$n_cores, test_lanes(lanes, tasks = 4L))
  expect_identical(capped$params$n_cores_requested, lanes)
  expect_identical(.check_run(fx, lanes)$params$n_cores_requested, lanes)
})

test_that("the family axis is split while the family context travels whole", {
  # The recorder planted here is inherited by a forked child and not by a
  # socket worker, which is a fresh session running the installed package.
  # Without forking there is no way to see what a task was handed; the socket
  # path's own coverage is in test-parallel-backend.R.
  skip_without_fork()
  fx <- .check_family_fixture()
  original <- .check_parent_family
  for (n_cores in unique(test_lanes(c(1L, 3L)))) {
    dir <- tempfile("ref_check-pools-")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    record <- .check_recorder(dir)
    testthat::local_mocked_bindings(
      .check_parent_family = function(family_id, ...) {
        dots <- list(...)
        # What each task was handed: the whole registered candidate catalog
        # (4 sires and 4 dams), not the one family's own two records.
        record(
          family_id = family_id,
          sire_pool = length(dots$sire_pool),
          dam_pool = length(dots$dam_pool)
        )
        do.call(original, c(list(family_id = family_id), dots))
      }
    )
    suppressMessages(check_reference_records(
      fx$genotype, fx$parents, fx$ref_sibs, n_cores = n_cores
    ))
    lines <- .check_record_lines(dir)
    expect_length(lines, 4L)
    expect_identical(
      sort(unique(sub("^family_id=([^|]*)\\|.*$", "\\1", lines))),
      c("FAM001", "FAM002", "FAM003", "FAM004")
    )
    expect_true(all(grepl("sire_pool=4", lines, fixed = TRUE)))
    expect_true(all(grepl("dam_pool=4", lines, fixed = TRUE)))
  }
})

test_that("the shared precompute is built by the workers, once each", {
  skip_without_fork()
  fx <- .check_family_fixture()
  original <- .bundle_precompute
  master_pid <- Sys.getpid()
  dir <- tempfile("ref_check-precompute-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  testthat::local_mocked_bindings(
    .bundle_precompute = function(...) {
      file.create(file.path(dir, paste0(Sys.getpid(), ".mark")))
      original(...)
    }
  )
  serial <- .check_run(fx, 1L)
  expect_length(list.files(dir), 1L)
  expect_identical(
    sub("\\.mark$", "", list.files(dir)), as.character(master_pid)
  )
  unlink(list.files(dir, full.names = TRUE))

  # Two workers, two families each: still one build per worker, because the
  # thunk caches on first real use inside that process.
  two <- .check_run(fx, 2L)
  pids <- sub("\\.mark$", "", list.files(dir))
  expect_length(pids, 2L)
  expect_length(unique(pids), 2L)
  expect_false(master_pid %in% as.integer(pids))
  # The duplicate build is the price of not building it in the master, and it is
  # the only difference the results may show -- none.
  expect_identical(
    .check_without_run_record(two), .check_without_run_record(serial)
  )

  # The same again at the widest dispatch this session allows: still one build
  # per worker, and the master's pid never among them.
  unlink(list.files(dir, full.names = TRUE))
  lanes <- test_lanes(3L)
  wide <- .check_run(fx, lanes)
  pids_wide <- sub("\\.mark$", "", list.files(dir))
  expect_length(pids_wide, lanes)
  expect_length(unique(pids_wide), lanes)
  expect_false(master_pid %in% as.integer(pids_wide))
  expect_identical(
    .check_without_run_record(wide), .check_without_run_record(serial)
  )
})

test_that("a family that fails stops the call, and the block is named", {
  skip_without_fork()
  fx <- .check_family_fixture()
  original <- .check_parent_family
  testthat::local_mocked_bindings(
    .check_parent_family = function(family_id, ...) {
      if (identical(family_id, "FAM003")) {
        stop("family-refused: ", family_id)
      }
      original(family_id, ...)
    }
  )
  serial <- tryCatch(.check_run(fx, 1L), error = function(e) e)
  expect_s3_class(serial, "error")
  expect_match(conditionMessage(serial), "family-refused: FAM003", fixed = TRUE)
  expect_false(grepl("Block", conditionMessage(serial), fixed = TRUE))

  # Four families over two lanes is 2 + 2, so FAM003 sits in the second block.
  expect_identical(lengths(parallel::splitIndices(4L, 2L)), c(2L, 2L))
  many <- tryCatch(.check_run(fx, 2L), error = function(e) e)
  expect_s3_class(many, "error")
  expect_match(conditionMessage(many), "Block 2 of 2", fixed = TRUE)
  expect_match(conditionMessage(many), "size 2", fixed = TRUE)
  expect_match(conditionMessage(many), "family-refused: FAM003", fixed = TRUE)
})

test_that("a failure in the first block is reported as the first block", {
  skip_without_fork()
  fx <- .check_family_fixture()
  original <- .check_parent_family
  testthat::local_mocked_bindings(
    .check_parent_family = function(family_id, ...) {
      if (identical(family_id, "FAM001")) {
        stop("first-family-refused")
      }
      original(family_id, ...)
    }
  )
  many <- tryCatch(.check_run(fx, 2L), error = function(e) e)
  expect_s3_class(many, "error")
  expect_match(conditionMessage(many), "Block 1 of 2", fixed = TRUE)
  expect_match(conditionMessage(many), "first-family-refused", fixed = TRUE)
})

test_that("a warning inside a family comes back once, in family order", {
  skip_without_fork()
  fx <- .check_family_fixture()
  original <- .check_parent_family
  testthat::local_mocked_bindings(
    .check_parent_family = function(family_id, ...) {
      if (identical(family_id, "FAM001")) {
        warning(structure(
          class = c("sibswift_test_family_warning", "warning", "condition"),
          list(message = "first-family-warning", call = NULL)
        ))
      }
      if (identical(family_id, "FAM003")) {
        warning(structure(
          class = c("sibswift_test_family_warning", "warning", "condition"),
          list(message = "third-family-warning", call = NULL)
        ))
      }
      original(family_id, ...)
    }
  )
  # The baseline is run with the same injected warnings in place (so the two
  # objects are comparable), with its own copy of them silenced.
  plain <- suppressWarnings(.check_run(fx, 1L))

  collect <- function(n_cores) {
    seen <- list()
    out <- withCallingHandlers(
      .check_run(fx, n_cores),
      warning = function(w) {
        seen[[length(seen) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    )
    list(result = out, warnings = seen)
  }

  for (n_cores in unique(test_lanes(c(1L, 2L, 3L)))) {
    got <- collect(n_cores)
    messages <- vapply(
      got$warnings, conditionMessage, character(1),
      USE.NAMES = FALSE
    )
    classes <- vapply(
      got$warnings,
      function(w) inherits(w, "sibswift_test_family_warning"),
      logical(1),
      USE.NAMES = FALSE
    )
    expect_identical(
      messages[classes], c("first-family-warning", "third-family-warning"),
      info = paste("n_cores =", n_cores)
    )
    expect_identical(sum(!classes), 0L)
    expect_identical(
      .check_without_run_record(got$result),
      .check_without_run_record(plain),
      info = paste("n_cores =", n_cores)
    )
  }
})

test_that("both family loops receive the lane count on one call", {
  skip_without_fork()
  fx <- .check_family_fixture()
  original_records <- .check_parent_records
  original_bundles <- .check_sibling_bundles
  seen <- list()
  testthat::local_mocked_bindings(
    .check_parent_records = function(...) {
      dots <- list(...)
      seen$records <<- c(seen$records, dots$n_cores)
      do.call(original_records, dots)
    },
    .check_sibling_bundles = function(...) {
      dots <- list(...)
      seen$bundles <<- c(seen$bundles, dots$n_cores)
      do.call(original_bundles, dots)
    }
  )
  lanes <- test_lanes(3L)
  .check_run(fx, 1L)
  expect_identical(seen$records, 1L)
  expect_identical(seen$bundles, 1L)
  seen <- list()
  .check_run(fx, lanes)
  expect_identical(seen$records, lanes)
  expect_identical(seen$bundles, lanes)
})

# Two of the four families have no registered parents at all: that is what puts
# the 0P provisional-pair search to work, and two of them is what gives it more
# than one task to spread.
.check_zero_p_fixture <- function(seed = 991L) {
  sim <- simulate_sibship_data(
    n_families = 4L, n_snps = 400L, n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 3L, n_unknown = 0L, missing_rate = 0.01,
    error_rate = 0.001, seed = seed
  )
  parents <- sim$parents
  zero_p <- c("FAM002", "FAM004")
  parents$sire_id[parents$family_id %in% zero_p] <- NA_character_
  parents$dam_id[parents$family_id %in% zero_p] <- NA_character_
  list(
    genotype = sim$genotype, parents = parents, ref_sibs = sim$ref_sibs,
    zero_p = zero_p
  )
}

test_that("a family with no registered parents is one task like any other", {
  # Same recorder as above: observable across a fork, not across a socket.
  skip_without_fork()
  fx <- .check_zero_p_fixture()
  original <- .search_0p_family
  for (n_cores in c(1L, 2L)) {
    dir <- tempfile("ref_check-0p-")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    record <- .check_recorder(dir)
    testthat::local_mocked_bindings(
      .search_0p_family = function(family_id, ...) {
        dots <- list(...)
        record(
          family_id = family_id,
          sire_pool = length(dots$sire_pool),
          dam_pool = length(dots$dam_pool),
          has_precompute = !is.null(dots$precompute)
        )
        do.call(original, c(list(family_id = family_id), dots))
      }
    )
    suppressMessages(check_reference_records(
      fx$genotype, fx$parents, fx$ref_sibs, n_cores = n_cores
    ))
    lines <- .check_record_lines(dir)
    expect_length(lines, 2L)
    expect_identical(
      sort(sub("^family_id=([^|]*)\\|.*$", "\\1", lines)), sort(fx$zero_p)
    )
    # The pool is the complete catalog built from the registered records, not
    # the (empty) own records of a family that has none.
    expect_true(all(grepl("sire_pool=2", lines, fixed = TRUE)))
    expect_true(all(grepl("dam_pool=2", lines, fixed = TRUE)))
  }
})

test_that("the 0P search is identical at every lane count", {
  fx <- .check_zero_p_fixture()
  serial <- .check_run(fx, 1L)
  expect_gt(nrow(serial$provisional_parent_pairs), 0L)
  for (n_cores in unique(test_lanes(c(2L, 4L, 9L)))) {
    expect_identical(
      .check_without_run_record(.check_run(fx, n_cores)),
      .check_without_run_record(serial),
      info = paste("n_cores =", n_cores)
    )
  }
})

test_that("the 0P search receives the lane count, and its failure names the block", {
  skip_without_fork()
  fx <- .check_zero_p_fixture()
  seen <- list()
  original_parents <- .search_0p_parents
  testthat::local_mocked_bindings(
    .search_0p_parents = function(...) {
      dots <- list(...)
      seen[[length(seen) + 1L]] <<- dots$n_cores
      do.call(original_parents, dots)
    }
  )
  .check_run(fx, 1L)
  expect_identical(seen, list(1L))
  seen <- list()
  .check_run(fx, 2L)
  expect_identical(seen, list(2L))

  original_family <- .search_0p_family
  testthat::local_mocked_bindings(
    .search_0p_family = function(family_id, ...) {
      if (identical(family_id, "FAM004")) {
        stop("zero-p-refused: ", family_id)
      }
      original_family(family_id, ...)
    }
  )
  serial <- tryCatch(.check_run(fx, 1L), error = function(e) e)
  expect_s3_class(serial, "error")
  expect_match(conditionMessage(serial), "zero-p-refused: FAM004", fixed = TRUE)
  # Two zero-P families over two lanes is one each, so FAM004 is block 2.
  many <- tryCatch(.check_run(fx, 2L), error = function(e) e)
  expect_s3_class(many, "error")
  expect_match(conditionMessage(many), "Block 2 of 2", fixed = TRUE)
  expect_match(conditionMessage(many), "zero-p-refused: FAM004", fixed = TRUE)
})

test_that("one family is one lane, and no fork is made for it", {
  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("a single family is not worth a fork")
    }
  )
  # One family and one reference sibling: every stage of the reference check has a single task, so
  # no stage can fill a second lane and nothing forks.
  one <- .check_family_fixture(n_families = 1L, n_ref_sibs_per_family = 1L)
  serial <- .check_run(one, 1L)
  wide <- .check_run(one, 4L)
  expect_identical(
    .check_without_run_record(wide), .check_without_run_record(serial)
  )
  expect_identical(wide$params$n_cores, 1L)
  expect_identical(wide$params$n_cores_requested, 4L)
  expect_identical(forked, 0L)
})

test_that("more lanes than families is capped, not an error", {
  skip_without_fork()
  # One reference sibling per family keeps the reference-sibling stage at the same task count, so the
  # family axis is what the cap here belongs to.
  two <- .check_family_fixture(n_families = 2L, n_ref_sibs_per_family = 1L)
  serial <- .check_run(two, 1L)
  wide <- .check_run(two, 8L)
  expect_identical(
    .check_without_run_record(wide), .check_without_run_record(serial)
  )
  expect_identical(wide$params$n_cores, 2L)
  expect_identical(wide$params$n_cores_requested, 8L)
})

test_that("the permutation rerun is pinned to one lane, and the record stays the outer call's", {
  skip_without_fork()
  fx <- .check_family_fixture()
  # A plan is what makes the rerun happen at all; the fixture itself is clean,
  # so the plan is handed in directly instead of building an ambiguous one.
  ref_sib <- fx$ref_sibs$individual_id[[1L]]
  other <- setdiff(unique(fx$ref_sibs$family_id), fx$ref_sibs$family_id[[1L]])[[1L]]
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
  seen <- list()
  original_records <- .check_parent_records
  testthat::local_mocked_bindings(
    .check_parent_records = function(...) {
      dots <- list(...)
      seen[[length(seen) + 1L]] <<- dots$n_cores
      do.call(original_records, dots)
    }
  )
  many <- .check_run(fx, 2L, apply_permutation = TRUE)
  expect_true(isTRUE(many$permutation_applied))
  expect_false(is.null(many$permutation_map))
  # The outer ref_check ran its family loops over two lanes; the rerun it triggered
  # is a separate call and never takes the outer lane count.
  expect_identical(seen, list(2L, 1L))
  expect_identical(many$params$n_cores, 2L)
  expect_identical(many$params$n_cores_requested, 2L)
})
