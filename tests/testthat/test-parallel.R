testthat::skip_on_cran()
# ============================================================================
# test-parallel.R -- the optional-parallelism skeleton and its entry parameter
# (design sibswift-X section 10.5, contract items 1, 2, 4, 6, 7).
#
# This file exercises the dispatch itself, directly, because it is the piece
# every stage will share. Stage-level regression (ref_check, scoring, decision)
# lives in test-parallel-ref_check-*.R, test-parallel-scoring.R and
# test-parallel-decision.R and is added with each stage.
#
# Scope of the run records at this commit: `params$n_cores_requested` is
# meaningful as soon as the parameter exists, while `params$n_cores` reports the
# widest dispatch a call actually made -- a stage that ran inside the call
# counts -- so it reads `1L` only where no stage of that call dispatched.
# ============================================================================

.parallel_fixture <- function(n_snps = 200L, seed = 1L) {
  sim <- simulate_sibship_data(n_families = 3, n_snps = n_snps, seed = seed)
  list(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$ref_sibs)
}

test_that("the dispatch returns what lapply returns, at every lane count", {
  skip_without_fork()
  index <- stats::setNames(seq_len(7L), paste0("task", seq_len(7L)))
  fun <- function(i) list(id = i, label = letters[[i]])
  serial <- lapply(index, fun)

  # 7 tasks over 3 lanes is 2 + 3 + 2 by splitIndices' own cut, and 5 over 3 is
  # 2 + 1 + 2: the uneven split is the one the package uses, not one injected
  # for the test.
  expect_identical(lengths(parallel::splitIndices(7L, 3L)), c(2L, 3L, 2L))
  expect_identical(lengths(parallel::splitIndices(5L, 3L)), c(2L, 1L, 2L))
  expect_identical(lengths(parallel::splitIndices(11L, 4L)), c(3L, 3L, 2L, 3L))

  # The lane counts this session may run: a wider request would stop inside the
  # dispatch rather than test anything (helper-package.R).
  for (n_cores in unique(test_lanes(c(2L, 3L, 5L, 7L)))) {
    expect_identical(.parallel_map(index, fun, n_cores), serial)
  }

  # More lanes than tasks dispatches at most one lane per task.
  expect_identical(.parallel_map(1:2, function(i) i * 2, 8L), list(2, 4))
  # A single task is not split, whatever the lane count.
  expect_identical(.parallel_map(1L, function(i) list(i), 8L), list(list(1L)))
  # No tasks means no dispatch, and no error.
  expect_identical(.parallel_map(integer(0), function(i) i, 4L), list())
  expect_identical(.parallel_map(character(0), function(i) i, 4L), list())
})

test_that("serial and parallel results agree exactly, with no tolerance", {
  skip_without_fork()
  index <- seq_len(11L)
  fun <- function(i) c(first = sqrt(i) * 1e-3, second = log(i + 0.5))
  serial <- lapply(index, fun)
  for (n_cores in unique(test_lanes(c(2L, 3L, 4L, 11L)))) {
    many <- .parallel_map(index, fun, n_cores)
    expect_identical(many, serial)
    expect_identical(max(abs(unlist(serial) - unlist(many))), 0)
  }
})

test_that("a hand-made uneven split merges exactly like the serial path", {
  skip_without_fork()
  index <- stats::setNames(seq_len(8L), paste0("t", seq_len(8L)))
  fun <- function(i) list(id = i, value = i^2)
  serial <- lapply(index, fun)

  # One split that is not splitIndices' own cut: the block sizes pin the merge
  # to each block's declared size instead of an assumed equal share. Three
  # unequal blocks where this session may fork three ways, two where it may not
  # (helper-package.R): 1 + 5 + 2, or 1 + 7.
  blocks <- if (test_core_limit() >= 3L) {
    list(1L, c(2L, 3L, 4L, 5L, 6L), c(7L, 8L))
  } else {
    list(1L, c(2L, 3L, 4L, 5L, 6L, 7L, 8L))
  }
  jobs <- lapply(seq_along(blocks), function(b) {
    list(block = b, values = index[blocks[[b]]])
  })
  results <- .parallel_fork(jobs, fun, compiler::enableJIT(-1L))
  expect_identical(
    .parallel_collect(results$value, lengths(blocks), index), serial
  )
})

test_that("NA positions survive the merge exactly as the serial path leaves them", {
  skip_without_fork()
  index <- seq_len(9L)
  fun <- function(i) {
    if (i %% 3L == 0L) {
      return(NA_real_)
    }
    if (i %% 3L == 1L) {
      return(c(i, NA, NA_integer_))
    }
    c(NA_real_, i)
  }
  serial <- lapply(index, fun)
  for (n_cores in unique(test_lanes(c(2L, 3L, 4L, 9L)))) {
    expect_identical(.parallel_map(index, fun, n_cores), serial)
  }
  # The count is the serial path's own, so a missing value cannot be dropped,
  # moved into another task's slot, or invented by the split.
  expect_identical(sum(is.na(unlist(serial, use.names = FALSE))), 12L)
})

test_that("a task may legitimately return NULL, and a failing task aborts", {
  skip_without_fork()
  # Six tasks cut into `lanes` blocks, which is the cut this session may run.
  # Task 5 is in the last block either way, and each block carries 6 / lanes.
  lanes <- test_lanes(3L)
  # The sibling-bundle stage skips families without producing a row, so NULL is
  # a real result and must not be read as a lost block.
  expect_identical(
    .parallel_map(1:6, function(i) if (i %% 2L == 0L) NULL else i, lanes),
    list(1L, NULL, 3L, NULL, 5L, NULL)
  )
  # A block whose last task returns NULL is where a result-assembly step that
  # shortens on NULL would show: one task per block here, so every block ends on
  # the NULL whatever the split is, while task i still has to come back in slot
  # i. `lapply` keeps one slot per task; the merge has to match it.
  expect_identical(
    .parallel_map(seq_len(lanes), function(i) NULL, lanes),
    rep(list(NULL), lanes)
  )
  expect_identical(
    .parallel_map(
      seq_len(lanes),
      function(i) if (i == lanes) NULL else i,
      lanes
    ),
    c(as.list(seq_len(lanes - 1L)), list(NULL))
  )

  failure <- try(
    .parallel_map(
      1:6,
      function(i) if (i == 5L) stop("task-5-refused") else i,
      lanes
    ),
    silent = TRUE
  )
  expect_s3_class(failure, "try-error")
  message <- conditionMessage(attr(failure, "condition"))
  expect_match(message, sprintf("Block %d of %d", lanes, lanes))
  expect_match(message, sprintf("size %d", 6L %/% lanes))
  expect_match(message, "task-5-refused")
})

test_that("a worker that dies is reported, not read as an unscored task", {
  skip_without_fork()
  # One task per lane, so a killed worker is always its own whole block: the
  # kill lands on the third lane where this session may run three, and on the
  # second where it may run two (helper-package.R).
  lanes <- test_lanes(4L)
  killed <- min(3L, lanes)
  # mclapply warns on its own that a core did not deliver; the point of the test
  # is the abort that replaces reading that as "this task was not scored".
  failure <- suppressWarnings(try(
    .parallel_map(
      seq_len(lanes),
      function(i) {
        if (i == killed) tools::pskill(Sys.getpid(), tools::SIGKILL) else i
      },
      lanes
    ),
    silent = TRUE
  ))
  expect_s3_class(failure, "try-error")
  message <- conditionMessage(attr(failure, "condition"))
  expect_match(message, "did not return a result")
  expect_match(message, sprintf("Block %d of %d", killed, lanes))
  expect_match(message, "size 1")
})

test_that("the merge refuses a missing, duplicated, reordered or resized block", {
  index <- stats::setNames(1:4, c("a", "b", "c", "d"))
  piece <- function(block, values) {
    list(block = block, value = as.list(values), warnings = list())
  }
  first <- piece(1L, index[1:2])
  second <- piece(2L, index[3:4])
  expect_identical(
    .parallel_collect(list(first, second), c(2L, 2L), index),
    as.list(index)
  )
  expect_error(
    .parallel_collect(list(first), c(2L, 2L), index),
    "missing or duplicated"
  )
  expect_error(
    .parallel_collect(list(first, second, second), c(2L, 2L), index),
    "missing or duplicated"
  )
  expect_error(
    .parallel_collect(list(second, first), c(2L, 2L), index),
    "out of order"
  )
  expect_error(
    .parallel_collect(list(first, NULL), c(2L, 2L), index),
    "did not return a result"
  )
  expect_error(
    .parallel_collect(
      list(first, piece(2L, index[3])),
      c(2L, 2L),
      index
    ),
    "1 result for 2 tasks"
  )

  # A child the dispatch could not create comes back as a try-error element, not
  # as a missing one (mclapply reports it that way). It aborts with the block's
  # position and the child's own message, and is never read as a lost task.
  fork_failed <- try(stop("could not fork"), silent = TRUE)
  failed <- expect_error(
    .parallel_collect(list(first, fork_failed), c(2L, 2L), index)
  )
  expect_match(conditionMessage(failed), "Block 2 of 2")
  expect_match(conditionMessage(failed), "could not fork")
})

test_that("a worker's warning reaches the master with content and class", {
  skip_without_fork()
  seen <- list()
  result <- withCallingHandlers(
    .parallel_map(
      1:6,
      function(i) {
        if (i == 2L || i == 5L) {
          warning(structure(
            class = c("sibswift_test_warning", "warning", "condition"),
            list(message = paste0("warning-of-task-", i), call = NULL)
          ))
        }
        i
      },
      2L
    ),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(result, as.list(1:6))
  expect_length(seen, 2L)
  expect_identical(
    vapply(seen, conditionMessage, character(1)),
    c("warning-of-task-2", "warning-of-task-5")
  )
  expect_true(all(vapply(seen, inherits, logical(1), "sibswift_test_warning")))
  # Two blocks of three, and the second warning comes from the second task of
  # the second block: the task it belongs to is in the warning itself, not left
  # to the order the re-emission happens in.
  expect_identical(
    vapply(seen, function(w) attr(w, "sibswift_task"), numeric(1)),
    c(2, 5),
    info = "the tag is the position in the index the dispatch was given"
  )
})

test_that("the merge places a warning on its task, and refuses one it cannot", {
  index <- stats::setNames(1:4, c("a", "b", "c", "d"))
  tagged <- function(task, message) {
    w <- structure(
      class = c("sibswift_test_warning", "warning", "condition"),
      list(message = message, call = NULL)
    )
    attr(w, "sibswift_task") <- task
    w
  }
  piece <- function(block, values, warnings = list()) {
    list(block = block, value = as.list(values), warnings = warnings)
  }
  seen <- list()
  merged <- withCallingHandlers(
    .parallel_collect(
      list(
        piece(1L, index[1:2], list(tagged(2L, "of-second-task"))),
        piece(2L, index[3:4], list(tagged(1L, "of-third-task")))
      ),
      c(2L, 2L),
      index
    ),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(merged, as.list(index))
  expect_identical(
    vapply(seen, conditionMessage, character(1)),
    c("of-second-task", "of-third-task")
  )
  expect_true(all(vapply(seen, inherits, logical(1), "sibswift_test_warning")))
  # A worker's tag is block-local, so the second block's first task reads 1
  # there and 3 in the caller's axis: the merge is what makes it placeable.
  expect_identical(
    vapply(seen, function(w) attr(w, "sibswift_task"), numeric(1)),
    c(2, 3)
  )

  # A warning that names no task of its block is a malformed piece, refused
  # rather than re-emitted under a position nobody can place -- whether it
  # names none at all (three tasks in a block of two) or is one of the block's
  # own tasks got lost.
  untagged <- structure(
    class = c("warning", "condition"),
    list(message = "untagged", call = NULL)
  )
  expect_error(
    .parallel_collect(
      list(
        piece(1L, index[1:2], list(untagged)),
        piece(2L, index[3:4])
      ),
      c(2L, 2L),
      index
    ),
    "names no task in it"
  )
  expect_error(
    .parallel_collect(
      list(
        piece(1L, index[1:2], list(tagged(3L, "outside-the-block"))),
        piece(2L, index[3:4])
      ),
      c(2L, 2L),
      index
    ),
    "names no task in it"
  )
})

test_that("a block handed over whole tags its warnings with the block's place", {
  skip_without_fork()
  # The scoring and decision stages hand the dispatch whole blocks rather than
  # one element per task, so the unit it was given is the block. The position a
  # warning comes back with is that block's place in the stage's split -- what
  # the stage itself built, and what maps back to the rows it covers.
  lanes <- test_lanes(2L)
  blocks <- parallel::splitIndices(2L * lanes, lanes)
  expected <- vapply(
    blocks,
    function(rows) paste0("rows-", paste(rows, collapse = "-")),
    character(1)
  )
  seen <- list()
  result <- withCallingHandlers(
    .parallel_map_blocks(
      blocks,
      function(rows) {
        warning(paste0("rows-", paste(rows, collapse = "-")))
        rows
      },
      lanes
    ),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(result, blocks)
  expect_identical(vapply(seen, conditionMessage, character(1)), expected)
  expect_identical(
    vapply(seen, function(w) attr(w, "sibswift_task"), numeric(1)),
    as.numeric(seq_along(blocks)),
    info = "the block's place in the split, not a row of the axis it covers"
  )
})

test_that("a cli warning keeps its own class across the fork", {
  skip_without_fork()
  lanes <- test_lanes(4L)
  seen <- list()
  withCallingHandlers(
    .parallel_map(
      seq_len(lanes),
      function(i) {
        if (i == lanes) cli::cli_warn(sprintf("cli-warning-of-task-%d", i))
        i
      },
      lanes
    ),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_length(seen, 1L)
  expect_match(conditionMessage(seen[[1]]), sprintf("cli-warning-of-task-%d", lanes))
  expect_true(inherits(seen[[1]], "rlang_warning"))
  # The task tag rides on a cli warning the same way: one task per lane, so the
  # last task is the last lane.
  expect_identical(attr(seen[[1]], "sibswift_task"), lanes)
})

test_that("the dispatch leaves the random number state alone", {
  skip_without_fork()
  set.seed(20261015)
  before <- .Random.seed
  invisible(.parallel_map(1:6, function(i) i, test_lanes(3L)))
  expect_identical(.Random.seed, before)

  # The same under the stream kind mclapply would otherwise manage itself.
  old <- RNGkind("L'Ecuyer-CMRG")
  on.exit(do.call(RNGkind, as.list(old)), add = TRUE)
  set.seed(20261015)
  before <- .Random.seed
  invisible(.parallel_map(1:6, function(i) i, test_lanes(3L)))
  expect_identical(.Random.seed, before)
})

test_that("a worker runs at the caller's JIT level, not at the level forking imposes", {
  skip_without_fork()
  # R turns the JIT off in every forked child (`parallel:::mcfork()` calls
  # `compiler::enableJIT(0)`), which stays invisible until a block is long
  # enough that its R loops run interpreted -- measured at 1.6-1.8x the CPU of
  # the same loops in the master. Each worker puts the caller's own level back.
  previous <- compiler::enableJIT(-1L)
  withr::defer(compiler::enableJIT(previous))

  compiler::enableJIT(3L)
  on <- unlist(.parallel_map(1:2, function(i) compiler::enableJIT(-1L), 2L))
  expect_identical(on, c(3L, 3L))

  # A caller who turned the JIT off gets workers with it off, not with it on.
  compiler::enableJIT(0L)
  off <- unlist(.parallel_map(1:2, function(i) compiler::enableJIT(-1L), 2L))
  expect_identical(off, c(0L, 0L))
})

test_that("n_cores is appended to every entry and defaults to the serial path", {
  # Design 10.5, contract item 1: the parameter goes at the end of the formals,
  # so no positional caller moves, and its default is the serial value.
  # `error_consistency` is a validated `control` entry, not a formal of
  # `assign_families`. The last two formals are therefore `backend` and
  # `n_cores`; `n_cores` remains the last argument on the other entries.
  for (entry in list(assign_families, check_reference_records, ref_sib_evidence)) {
    expect_identical(formals(entry)$n_cores, 1L)
  }
  expect_identical(
    tail(names(formals(assign_families)), 2L),
    c("backend", "n_cores")
  )
  for (entry in list(check_reference_records, ref_sib_evidence)) {
    expect_identical(tail(names(formals(entry)), 1L), "n_cores")
  }
})

test_that("the default and an explicit n_cores = 1L are one object and never fork", {
  fixture <- .parallel_fixture()
  default <- assign_families(fixture$genotype, fixture$parents, fixture$ref_sibs)
  explicit <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = 1L
  )
  # Native call counters are runtime diagnostics and may differ between
  # repeated runs; every other field must be identical.
  expect_identical(
    strip_native_call_counts(default),
    strip_native_call_counts(explicit)
  )
  expect_identical(default$params$n_cores, 1L)
  expect_identical(default$params$n_cores_requested, 1L)

  forked <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("the serial path must not fork")
    }
  )
  again <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = 1L
  )
  expect_identical(
    strip_native_call_counts(again),
    strip_native_call_counts(default)
  )
  expect_identical(forked, 0L)
})

test_that("n_cores is validated at every entry", {
  fixture <- .parallel_fixture()
  for (bad in list(0L, -1L, 2.5, "two", NA_integer_, c(1L, 2L))) {
    expect_error(
      assign_families(fixture$genotype, fixture$parents, fixture$ref_sibs, n_cores = bad),
      "n_cores"
    )
    expect_error(
      check_reference_records(fixture$genotype, fixture$parents, fixture$ref_sibs, n_cores = bad),
      "n_cores"
    )
    expect_error(
      ref_sib_evidence(fixture$genotype, fixture$ref_sibs, fixture$parents, n_cores = bad),
      "n_cores"
    )
  }
})

test_that("a call runs serially, and says so once, when neither backend can start", {
  fixture <- .parallel_fixture()
  serial <- assign_families(fixture$genotype, fixture$parents, fixture$ref_sibs)

  # The shape of a session with no forking and no sockets: the fork backend is
  # out because the platform has none, and the socket backend cannot start a
  # cluster. This is the one route back to serial (design 10.5.5, item 8).
  seen <- list()
  testthat::local_mocked_bindings(
    .parallel_can_fork = function() FALSE,
    .parallel_psock = function(jobs, fun, jit_level, ...) {
      simpleError("cannot open a socket in this session")
    }
  )
  withCallingHandlers(
    fallback <- assign_families(
      fixture$genotype, fixture$parents, fixture$ref_sibs,
      n_cores = 3L
    ),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )

  # One warning per call, not one per dispatch: the assignment dispatches once
  # per stage and once per reference-sibling round, and the reason never changes between
  # them.
  expect_length(seen, 1L)
  message <- conditionMessage(seen[[1L]])
  expect_match(message, "Parallel execution is unavailable")
  expect_match(message, "n_cores = 3")
  expect_match(message, "cannot open a socket in this session")
  expect_true(inherits(seen[[1L]], "sibswift_parallel_unavailable"))

  expect_identical(fallback$params$n_cores, 1L)
  expect_identical(fallback$params$n_cores_requested, 3L)
  # The ref_check still keeps its own record of its own run.
  expect_identical(fallback$reference_check$params$n_cores, 1L)
  expect_identical(fallback$reference_check$params$n_cores_requested, 3L)
  # Falling back changes no number.
  expect_identical(fallback$assignment, serial$assignment)
  expect_identical(fallback$topk, serial$topk)
  expect_identical(fallback$score_matrix, serial$score_matrix)
})

test_that("the assignment record summarizes every stage the call dispatched", {
  skip_without_fork()
  fixture <- .parallel_fixture()
  lanes <- test_lanes(4L)
  result <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = lanes
  )
  expect_identical(result$params$n_cores_requested, lanes)
  expect_identical(result$reference_check$params$n_cores_requested, lanes)
  # The ref_check object keeps its own record of its own run: its three families
  # can fill three lanes and its six reference siblings six, so its record is the wider
  # stage's count -- as many lanes as this session was allowed to run.
  expect_identical(result$reference_check$params$n_cores, lanes)
  # The assignment object summarizes the stages this call ran (design 10.5.5,
  # item 1): the reference check stage dispatched, and so did the assignment stage that
  # follows it, each filling every lane it was allowed. The record reads the
  # wider of the two, not either stage's own count alone.
  expect_identical(result$params$n_cores, lanes)

  # A frozen ref_check leaves the call with no ref_check stage to dispatch, so the
  # record reflects the assignment stage alone -- which now dispatches too, and
  # fills the same lanes (design 10.5.5, item 1).
  frozen <- check_reference_records(
    fixture$genotype, fixture$parents, fixture$ref_sibs
  )
  frozen_run <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    reference_check = frozen, n_cores = lanes
  )
  expect_identical(frozen_run$params$n_cores, lanes)
  expect_identical(frozen_run$params$n_cores_requested, lanes)
  # The frozen ref_check reported the run it was given when it was computed: the
  # default, one lane.
  expect_identical(frozen_run$reference_check$params$n_cores, 1L)

  trust <- ref_sib_evidence(
    fixture$genotype, fixture$ref_sibs, fixture$parents,
    n_cores = lanes
  )
  expect_true(is.data.frame(trust))
})

test_that("the reference check's permutation recompute does not overwrite the outer record", {
  skip_without_fork()
  # The recompute the reference check runs recursively is pinned at one lane (design
  # 10.5.5, item 1), but the object handed back is the outer call's ref_check, so it
  # must still carry the outer request rather than the pinned recompute's value.
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8117
  ))
  parents <- sim$parents
  parents$dam_id <- NA_character_
  ref_sibs <- sim$ref_sibs
  swap <- sort(unique(ref_sibs$family_id))[1:2]
  first <- which(ref_sibs$family_id == swap[[1L]])
  second <- which(ref_sibs$family_id == swap[[2L]])
  ref_sibs$family_id[c(first, second)] <-
    c(ref_sibs$family_id[second], ref_sibs$family_id[first])

  lanes <- test_lanes(3L)
  applied <- suppressMessages(check_reference_records(
    sim$genotype, parents, ref_sibs,
    min_effective_markers = 20, apply_permutation = TRUE, n_cores = lanes
  ))
  expect_true(applied$permutation_applied)
  expect_identical(applied$params$n_cores_requested, lanes)
  # The outer reference check's own count, which is what the object handed back must
  # carry: three families fill three lanes, its six reference siblings six, so the record
  # is as many lanes as this session was allowed to run. The pinned recompute
  # ran one lane, and its count must not be what the caller reads here.
  expect_identical(applied$params$n_cores, lanes)
})

test_that("a parallel entry inside a worker refuses to nest", {
  skip_without_fork()
  fixture <- .parallel_fixture()
  inside <- .parallel_map(
    1:2,
    function(i) {
      refusal <- function(expr) {
        tryCatch(expr, error = function(e) conditionMessage(e))
      }
      c(
        assign = refusal(assign_families(
          fixture$genotype, fixture$parents, fixture$ref_sibs,
          n_cores = 2L
        )),
        ref_check = refusal(check_reference_records(
          fixture$genotype, fixture$parents, fixture$ref_sibs,
          n_cores = 2L
        )),
        trust = refusal(ref_sib_evidence(
          fixture$genotype, fixture$ref_sibs, fixture$parents,
          n_cores = 2L
        )),
        dispatch = refusal(.parallel_map(1:2, function(j) j, 2L))
      )
    },
    2L
  )
  for (entry in names(inside[[1]])) {
    expect_match(inside[[1]][[entry]], "cannot run in parallel", info = entry)
  }

  # `n_cores = 1L` is how the package pins its own inner calls, and it stays
  # allowed inside a worker.
  allowed <- .parallel_map(
    1:2,
    function(i) length(.parallel_map(1:3, function(j) j, 1L)),
    2L
  )
  expect_identical(allowed, list(3L, 3L))
})

test_that("an interrupted dispatch leaves no worker process behind", {
  skip_on_cran()
  skip_on_os("windows")

  # The probe runs in a process of its own, which inherits this session's
  # allowance, so the lane count it forks is derived the same way.
  lanes <- test_lanes(4L)
  root <- testthat::test_path("..", "..")
  script <- tempfile("sibswift-interrupt-", fileext = ".R")
  master_file <- tempfile("sibswift-master-", fileext = ".pid")
  kid_dir <- tempfile("sibswift-kids-")
  writeLines(
    c(
      sprintf("master_file <- %s", deparse(master_file)),
      sprintf("kid_dir <- %s", deparse(kid_dir)),
      sprintf("root <- %s", deparse(root)),
      "loaded <- FALSE",
      "if (requireNamespace('pkgload', quietly = TRUE)) {",
      "  loaded <- isTRUE(tryCatch({",
      "    pkgload::load_all(root, quiet = TRUE); TRUE",
      "  }, error = function(e) FALSE))",
      "}",
      "if (!loaded) suppressWarnings(library(sibswift))",
      "if (!exists('.parallel_map', envir = asNamespace('sibswift'), inherits = FALSE)) {",
      "  quit(save = 'no', status = 3L)",
      "}",
      "dir.create(kid_dir)",
      "cat(Sys.getpid(), '\\n', sep = '', file = master_file)",
      sprintf("invisible(sibswift:::.parallel_map(1:%d, function(i) {", lanes),
      "  worker <- as.character(Sys.getpid())",
      "  writeLines(worker, file.path(kid_dir, worker))",
      "  Sys.sleep(120)",
      "  i",
      sprintf("}, %dL))", lanes)
    ),
    script
  )

  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(script),
    stdout = FALSE,
    stderr = FALSE,
    wait = FALSE
  )
  skip_if_not(identical(status, 0L), "could not start the probe process")

  wait_for <- function(path) {
    deadline <- Sys.time() + 60
    while (!file.exists(path) && Sys.time() < deadline) {
      Sys.sleep(0.25)
    }
    file.exists(path)
  }
  skip_if_not(wait_for(master_file), "the probe process never started")
  master <- as.integer(readLines(master_file, warn = FALSE)[[1]])
  on.exit(tools::pskill(master, tools::SIGKILL), add = TRUE)

  deadline <- Sys.time() + 120
  kids <- integer(0)
  while (length(kids) < lanes && Sys.time() < deadline && dir.exists(sprintf("/proc/%d", master))) {
    Sys.sleep(0.25)
    if (dir.exists(kid_dir)) {
      kids <- unique(as.integer(list.files(kid_dir)))
    }
  }
  skip_if_not(length(kids) >= min(2L, lanes), "the probe never forked a worker")

  tools::pskill(master, tools::SIGINT)
  Sys.sleep(5)
  alive <- kids[dir.exists(sprintf("/proc/%d", kids))]
  expect_identical(alive, integer(0))

  unlink(c(script, master_file, kid_dir), recursive = TRUE)
})
