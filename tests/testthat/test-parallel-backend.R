testthat::skip_on_cran()
# ============================================================================
# test-parallel-backend.R -- which backend carries a dispatch, and the socket
# backend itself (design sibswift-X section 10.5, contract items 4, 5, 7, 8).
#
# The fork backend is watched elsewhere by standing in for
# `.parallel_fork()`: the work then stays in this session, and the values
# can be checked as they come back. A socket worker is a separate R session and
# cannot be stood in for that way, so this file checks two other things: that
# the choice between the backends follows the rules, and that a real socket
# cluster returns the numbers the serial path returns.
#
# Nothing here watches the fork backend specifically, so the file runs on every
# platform -- on one without forking it is the only place the parallel stages
# are exercised at all.
#
# Every test below that starts a socket cluster opens with
# `test_socket_library()`, which is also the gate a coverage run is asked
# at: under covr those tests report themselves as skipped, and the helper says
# why. They are asked in full in every other run, `R CMD check` included.
# ============================================================================

.backend_fixture <- function(n_snps = 200L, seed = 1L, n_families = 3L) {
  sim <- simulate_sibship_data(n_families = n_families, n_snps = n_snps, seed = seed)
  list(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    # The row axis of the scoring stage, for the tests that call it directly.
    test_ids = names(sim$true_labels)
  )
}

# The envelope a worker returns, built in this session: a stand-in for a backend
# that hands work to another process, used where the test is about the choice of
# backend rather than about the backend's own machinery. It applies the same
# wrapping and answers in the same `list(value =, workers =)` shape a real
# backend answers in, so a test that stands one in is not exercising a shape no
# backend has.
synchronous_envelope <- function(jobs, fun, score_backend = NULL, wrap = FALSE) {
  fun <- getFromNamespace(".parallel_wrap", test_pkg_name())(fun, wrap) # nolint: object_usage_linter. # helper fn
  list(
    value = lapply(jobs, function(job) {
      list(block = job$block, value = lapply(job$values, fun), warnings = list())
    }),
    workers = length(jobs)
  )
}

test_that("the backend option is refused outside its table, and read at the dispatch", {
  # The value is read where a dispatch would happen, so a call that dispatches
  # nothing (`n_cores = 1L`) never reads it and cannot fail on it.
  for (bad in list("nope", "FORK", "", NA_character_, 3L, c("fork", "psock"), character(0))) {
    withr::local_options(sibswift.parallel_backend = bad)
    expect_error(.parallel_map(1:4, identity, 2L), "sibswift\\.parallel_backend")
    expect_identical(.parallel_map(1:4, identity, 1L), as.list(1:4))
  }
  for (good in c("auto", "fork", "psock", "serial")) {
    withr::local_options(sibswift.parallel_backend = good)
    expect_identical(getFromNamespace(".parallel_backend", test_pkg_name())(), good)
  }
})

test_that("fork support excludes macOS and non-Unix platforms", {
  can_fork <- getFromNamespace(".parallel_can_fork", test_pkg_name())
  expect_true(can_fork(sysname = "Linux", os_type = "unix"))
  expect_false(can_fork(sysname = "Darwin", os_type = "unix"))
  expect_false(can_fork(sysname = "Windows", os_type = "windows"))
})

test_that("the serial backend dispatches nothing, whatever is requested", {
  fixture <- .backend_fixture()
  serial <- assign_families(fixture$genotype, fixture$parents, fixture$ref_sibs)

  dispatched <- 0L
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      dispatched <<- dispatched + 1L
      stop("the serial backend must not dispatch")
    },
    .parallel_psock = function(jobs, fun, jit_level, ...) {
      dispatched <<- dispatched + 1L
      stop("the serial backend must not dispatch")
    }
  )
  withr::local_options(sibswift.parallel_backend = "serial")
  quiet <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = 3L
  )

  expect_identical(dispatched, 0L)
  expect_identical(quiet$params$n_cores, 1L)
  expect_identical(quiet$params$n_cores_requested, 3L)
  expect_identical(quiet$assignment, serial$assignment)
  expect_identical(quiet$topk, serial$topk)
  expect_identical(quiet$score_matrix, serial$score_matrix)
})

test_that("the fork backend carries the dispatch wherever the package supports it", {
  skip_without_fork()
  forked <- list()
  testthat::local_mocked_bindings(
    .parallel_fork = function(jobs, fun, jit_level, score_backend, wrap,
                                   worker_options = NULL) {
      forked[[length(forked) + 1L]] <<- jobs
      synchronous_envelope(jobs, fun, score_backend, wrap)
    },
    .parallel_psock = function(jobs, fun, jit_level, ...) {
      stop("the socket backend must not be reached where forking exists")
    }
  )
  withr::local_options(sibswift.parallel_backend = "auto")
  index <- stats::setNames(seq_len(6L), paste0("t", seq_len(6L)))
  expect_identical(
    .parallel_map(index, function(i) i^2, 3L),
    lapply(index, function(i) i^2)
  )
  expect_identical(lengths(forked), 3L)
})

test_that("where the platform cannot fork, the socket backend carries the dispatch", {
  # This is the shape of every Windows session, and it is the rule that replaced
  # "no forking means serial" (design 10.5.5, item 8). It runs anywhere.
  forked <- 0L
  sockets <- list()
  testthat::local_mocked_bindings(
    .parallel_can_fork = function() FALSE,
    .parallel_fork = function(jobs, fun, jit_level, ...) {
      forked <<- forked + 1L
      stop("the fork backend must not be reached on a platform without forking")
    },
    .parallel_psock = function(jobs, fun, jit_level, score_backend, wrap,
                                    worker_options = NULL) {
      sockets[[length(sockets) + 1L]] <<- jobs
      synchronous_envelope(jobs, fun, score_backend, wrap)
    }
  )
  withr::local_options(sibswift.parallel_backend = "auto")
  index <- seq_len(6L)
  expect_identical(.parallel_map(index, function(i) i * 2, 3L), as.list(index * 2))
  expect_identical(forked, 0L)
  expect_identical(lengths(sockets), 3L)
})

test_that("asking for the fork backend where it cannot run is refused, not rerouted", {
  fixture <- .backend_fixture()
  testthat::local_mocked_bindings(.parallel_can_fork = function() FALSE)
  withr::local_options(sibswift.parallel_backend = "fork")
  expect_error(.parallel_map(1:4, identity, 2L), "not supported on this platform")
  expect_error(
    assign_families(fixture$genotype, fixture$parents, fixture$ref_sibs, n_cores = 2L),
    "sibswift\\.parallel_backend"
  )
  expect_error(
    check_reference_records(
      fixture$genotype, fixture$parents, fixture$ref_sibs,
      n_cores = 2L
    ),
    "sibswift\\.parallel_backend"
  )
  # The serial path is not affected: it reads no backend at all.
  expect_no_error(assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = 1L
  ))
})

test_that("the dispatch refuses to run when the serial backend was selected", {
  withr::local_options(sibswift.parallel_backend = "serial")
  expect_error(
    .parallel_map(1:4, identity, 2L),
    "internal inconsistency"
  )
})

test_that("the socket backend matches serial with internal matrix products", {
  test_socket_library()
  lanes <- test_lanes(2L)
  fixture <- .backend_fixture(n_snps = 600L, seed = 11L, n_families = 6L)
  withr::local_options(matprod = "internal")

  withr::local_options(sibswift.parallel_backend = "serial")
  serial <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = lanes
  )

  withr::local_options(sibswift.parallel_backend = "psock")
  sock <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = lanes
  )

  # The socket cluster really ran: a session that cannot start one would have
  # continued serially, and the comparison below would then be serial against
  # serial and prove nothing.
  expect_identical(sock$params$n_cores, lanes)
  expect_identical(sock$params$n_cores_requested, lanes)

  expect_identical(sock$assignment, serial$assignment)
  expect_identical(sock$topk, serial$topk)
  expect_identical(sock$score_matrix, serial$score_matrix)
  # The ref_check stages are dispatched too, so the reference check's own tables are part of
  # the comparison, not only its run record.
  for (field in c("ref_sibs", "parents", "bundles", "families", "checked_parents")) {
    expect_identical(
      sock$reference_check[[field]],
      serial$reference_check[[field]]
    )
  }
  # Every column, not a summary: characters and integers exactly, floats with a
  # maximum absolute difference of zero.
  for (column in names(serial$assignment)) {
    expect_identical(sock$assignment[[column]], serial$assignment[[column]])
  }
  expect_identical(
    max(abs(as.matrix(sock$score_matrix) - as.matrix(serial$score_matrix))),
    0
  )
  expect_identical(
    sum(is.na(as.matrix(sock$score_matrix))),
    sum(is.na(as.matrix(serial$score_matrix)))
  )
})

test_that("a socket worker's warning comes back with its task, content and class", {
  test_socket_library()
  lanes <- test_lanes(2L)
  withr::local_options(sibswift.parallel_backend = "psock")
  seen <- list()
  result <- withCallingHandlers(
    .parallel_map(
      1:4,
      function(i) {
        if (i %% 2L == 0L) {
          warning(structure(
            class = c("sibswift_test_warning", "warning", "condition"),
            list(message = paste0("warning-of-task-", i), call = NULL)
          ))
        }
        i
      },
      lanes
    ),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(result, as.list(1:4))
  # The envelope crosses a socket on its way back, so the tag has to survive
  # being serialized out of the worker as well as the re-emission in this
  # session -- the socket backend is the one a platform without forking runs.
  expect_identical(
    vapply(seen, conditionMessage, character(1)),
    c("warning-of-task-2", "warning-of-task-4")
  )
  expect_true(all(vapply(seen, inherits, logical(1), "sibswift_test_warning")))
  expect_identical(
    vapply(seen, function(w) attr(w, "sibswift_task"), numeric(1)),
    c(2, 4)
  )
})

test_that("one cluster serves the whole call, and is gone when the call returns", {
  test_socket_library()
  fixture <- .backend_fixture()
  asked <- 0L
  built <- 0L
  released <- 0L
  last <- NULL
  original_cluster <- .parallel_cluster
  original_release <- .parallel_release_cluster
  testthat::local_mocked_bindings(
    .parallel_cluster = function(n_workers) {
      # Every dispatch asks for a cluster; only the first ask is answered with a
      # new one. The same object handed back again is the reuse, so the count is
      # of cluster objects that appear, not of asks.
      asked <<- asked + 1L
      cl <- original_cluster(n_workers)
      if (!identical(cl, last)) {
        built <<- built + 1L
        last <<- cl
      }
      cl
    },
    .parallel_release_cluster = function() {
      released <<- released + 1L
      original_release()
    }
  )
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  withr::local_options(sibswift.parallel_backend = "psock")
  result <- assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = test_lanes(2L)
  )

  # The call dispatches once per stage and once per reference-sibling round; the cluster is
  # started once and kept across all of them (design 10.5.5, item 8).
  expect_gte(asked, 2L)
  expect_identical(built, 1L)
  expect_gte(released, 1L)
  expect_null(state$cluster)
  expect_identical(state$cluster_size, 0L)
  expect_identical(state$depth, 0L)
  expect_identical(result$params$n_cores, test_lanes(2L))
})

test_that("a socket worker that stops without answering aborts, and says it cannot name the block", {
  test_socket_library()
  index <- stats::setNames(seq_len(6L), paste0("t", seq_len(6L)))
  fun <- function(i) {
    if (identical(i, 2L)) {
      # Leave the session without returning: the socket goes with it, and this
      # is the failure the two backends report differently (design 10.5.5,
      # item 8).
      quit(save = "no", status = 0L)
    }
    i
  }
  lanes <- test_lanes(2L)
  withr::local_options(sibswift.parallel_backend = "psock")
  # The dispatch is called directly here, so no entry scope closes around it and
  # the cluster it built is this test's to release.
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())
  got <- tryCatch(
    list(ok = .parallel_map(index, fun, lanes)),
    error = function(e) e
  )
  # Aborted, and nothing partial came back in place of a result. The count the
  # message carries is the dispatch's block count -- one block per worker, not
  # one per task -- which is the number it cannot narrow down to a block.
  expect_s3_class(got, "error")
  expect_match(conditionMessage(got), "for the call, not for a block")
  expect_match(conditionMessage(got), paste(lanes, "blocks"), fixed = TRUE)
})

test_that("every parallel entry is refused inside a socket worker", {
  test_socket_library()
  fixture <- .backend_fixture()
  withr::local_options(sibswift.parallel_backend = "psock")
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())
  # The refusal is caught in the worker and comes back as a value, so one
  # entry's demand for lanes does not hide the next entry's answer.
  refused <- function(expr) {
    tryCatch(
      {
        force(expr)
        NA_character_
      },
      error = function(e) conditionMessage(e)
    )
  }
  got <- .parallel_map(
    seq_len(2L),
    function(i) {
      c(
        assign = refused(assign_families(
          fixture$genotype, fixture$parents, fixture$ref_sibs,
          n_cores = 2L
        )),
        ref_check = refused(check_reference_records(
          fixture$genotype, fixture$parents, fixture$ref_sibs,
          n_cores = 2L
        )),
        score = refused(sibswift:::.score_tests(n_cores = 2L)),
        lanes = refused(sibswift:::.parallel_guard(2L, "an inner call")),
        one = refused(sibswift:::.parallel_guard(1L, "an inner call"))
      )
    },
    test_lanes(2L)
  )
  # All three entries, and the dispatch entry underneath them, refuse a request
  # for lanes from inside a worker. `.score_tests()` is called with nothing
  # but `n_cores`: the refusal comes before any input is looked at, which is what
  # keeps the rule the same on every input.
  for (entry in c("assign", "ref_check", "score", "lanes")) {
    expect_match(
      vapply(got, function(x) x[[entry]], character(1)),
      "cannot run in parallel"
    )
  }
  expect_match(
    vapply(got, function(x) x[["assign"]], character(1)),
    "assign_families\\(\\)",
  )
  expect_match(
    vapply(got, function(x) x[["score"]], character(1)),
    "\\.score_tests\\(\\)"
  )
  # One lane is how the package pins its own inner calls, so it stays allowed
  # inside a worker.
  expect_true(all(is.na(vapply(got, function(x) x[["one"]], character(1)))))
})

# ============================================================================
# The socket regression surface: what a socket worker does that a forked child
# does not. It starts as a fresh session with none of this session's options,
# it holds a context that was sent to it once instead of on every dispatch, and
# a call that is interrupted has to take its worker sessions with it.
# ============================================================================

test_that("workers receive numerical options on every dispatch", {
  test_socket_library()
  lanes <- test_lanes(2L)
  saved <- .parallel_scope_begin(lanes, axis_bound = lanes)
  withr::defer(.parallel_scope_end(saved))
  backends <- "psock"
  if (getFromNamespace(".parallel_can_fork", test_pkg_name())()) {
    backends <- c(backends, "fork")
  }
  read_back <- function(i) {
    list(
      pid = Sys.getpid(),
      matprod = getOption("matprod"),
      batch = getOption("sibswift.candidate_batch")
    )
  }
  for (backend in backends) {
    withr::local_options(sibswift.parallel_backend = backend)
    previous_pids <- NULL
    settings <- list(
      list(matprod = "internal", sibswift.candidate_batch = FALSE),
      list(matprod = "blas", sibswift.candidate_batch = TRUE),
      list(matprod = "default", sibswift.candidate_batch = NULL)
    )
    for (setting in settings) {
      withr::local_options(setting)
      got <- .parallel_map(seq_len(lanes), read_back, lanes)
      pids <- vapply(got, `[[`, integer(1), "pid")
      expect_true(all(pids != Sys.getpid()))
      expect_length(unique(pids), lanes)
      if (backend == "psock" && !is.null(previous_pids)) {
        expect_identical(pids, previous_pids)
      }
      previous_pids <- pids
      for (worker in got) {
        expect_identical(worker$matprod, getOption("matprod"))
        expect_identical(worker$batch, getOption("sibswift.candidate_batch"))
      }
    }
  }
})

test_that("the scoring backend is decided in this session and read back in the worker", {
  test_socket_library()
  lanes <- test_lanes(2L)
  withr::local_options(sibswift.parallel_backend = "psock")
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())
  pkg <- test_pkg_name()
  read_back <- function(i) {
    c(
      frozen = as.character(
        getFromNamespace(".parallel_state", pkg)$score_backend
      ),
      resolved = getFromNamespace(".score_backend", pkg)(
        "score_tests_block_cpp"
      ),
      local = as.character(getOption("sibswift.score_backend", "cpp"))
    )
  }
  for (choice in c("R", "cpp")) {
    withr::local_options(sibswift.score_backend = choice)
    got <- .parallel_map(1:2, read_back, lanes)
    expect_identical(
      vapply(got, function(x) x[["frozen"]], character(1)),
      rep(choice, 2L)
    )
    # A socket worker is a fresh session: the option was never inherited, so its
    # own reading is the default. What it runs is the value that came with the
    # dispatch, which is the line this test is about.
    expect_identical(
      vapply(got, function(x) x[["local"]], character(1)),
      rep("cpp", 2L)
    )
  }
  withr::local_options(sibswift.score_backend = "R")
  got <- .parallel_map(1:2, read_back, lanes)
  expect_identical(
    vapply(got, function(x) x[["resolved"]], character(1)),
    rep("R", 2L)
  )
})

test_that("the pure-R scoring path crosses a socket with its missing values intact", {
  test_socket_library()
  lanes <- test_lanes(2L)
  fixture <- .backend_fixture()
  genotype <- fixture$genotype
  set.seed(20261016L)
  # Markers missing here and there, on top of the simulation's own holes.
  genotype[sample(length(genotype), length(genotype) %/% 20L)] <- NA_integer_
  # And one candidate with no call at all. Holes scattered over the matrix are
  # answered marker by marker and this fixture still scores to numbers; a whole
  # row of them is the case that has to come back as an NA row, in the right
  # place and in the right number, however the row was carried.
  blank <- setdiff(fixture$test_ids, fixture$ref_sibs$individual_id)[[1L]]
  genotype[blank, ] <- NA_integer_

  # What keeps this call on the per-individual path is the argument below, not
  # `sibswift.score_backend`: that option picks the kernel *inside* a piece, and
  # with the compiled kernel installed the "cpp" default would take the whole
  # matrix down the other road and never enter `.score_tests()` -- the
  # stage under test. Standing in for the compiled entry makes that reroute
  # loud instead of leaving a test that passes without covering what it names.
  testthat::local_mocked_bindings(
    .predictive_scores_cpp = function(...) {
      stop("this call has to stay on the per-individual path")
    }
  )
  # The inner kernel is named too, so both arms run the same pure-R arithmetic
  # rather than one of them reaching for the compiled block kernel.
  withr::local_options(sibswift.score_backend = "R")

  score <- function(n_cores) {
    .family_predictive_scores(
      genotype = genotype,
      parents = fixture$parents,
      ref_sibs = fixture$ref_sibs,
      test_ids = fixture$test_ids,
      backend = "R",
      n_cores = n_cores
    )
  }

  # The serial arm asks for one lane -- the option that dispatches nothing is
  # the diagnostic opt-out and is refused when a lane count is requested with
  # it, so one lane is how a stage that runs in this session says so.
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())
  withr::local_options(sibswift.parallel_backend = "psock")
  serial <- score(1L)
  exported <- state$psock_key
  sock <- score(lanes)

  # The work really left this session: a context was filed for the workers,
  # which is what a socket dispatch does and what a call that quietly stayed
  # here -- or was capped down to one lane -- would not do.
  expect_gt(state$psock_key, exported)

  # Field for field: the four matrices, the two effective-marker counts and the
  # background vector, NA in the same places and in the same number.
  expect_identical(.scoring_surface(sock), .scoring_surface(serial))
  for (field in c(
    "log_bf_matrix", "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix", "maternal_half_sib_loglik_matrix"
  )) {
    expect_true(all(is.na(sock[[field]][blank, ])), info = field)
    expect_identical(
      which(is.na(sock[[field]])),
      which(is.na(serial[[field]])),
      info = field
    )
  }
  expect_true(is.na(sock$background_loglik[[blank]]))
  expect_identical(
    which(is.na(sock$background_loglik)),
    which(is.na(serial$background_loglik))
  )
})

test_that("the reference check's convergence record is the same across a socket", {
  test_socket_library()
  lanes <- test_lanes(2L)
  fixture <- .backend_fixture()
  withr::local_options(sibswift.parallel_backend = "serial")
  serial <- check_reference_records(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = lanes
  )
  withr::local_options(sibswift.parallel_backend = "psock")
  sock <- check_reference_records(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = lanes
  )

  expect_identical(sock$params$n_cores, lanes)
  expect_identical(sock$convergence, serial$convergence)
  # The record is the reference check's own state carried across rounds, which is what a
  # socket has to send again on every round; a record that never ran would make
  # the comparison above vacuous.
  expect_gt(serial$convergence$iterations, 0L)
  expect_identical(
    length(serial$convergence$max_change_trace),
    as.integer(serial$convergence$iterations)
  )
  expect_identical(sock$ref_sib_log_bf_matrix, serial$ref_sib_log_bf_matrix)
  expect_identical(
    sock$ref_sib_effective_marker_count,
    serial$ref_sib_effective_marker_count
  )
  expect_identical(sock$ref_sibs, serial$ref_sibs)
})

test_that("a socket call leaves this session's random number stream where it found it", {
  test_socket_library()
  fixture <- .backend_fixture()
  withr::local_options(sibswift.parallel_backend = "psock")
  set.seed(20261016L)
  before <- .Random.seed
  invisible(assign_families(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = test_lanes(2L)
  ))
  expect_identical(.Random.seed, before)
})

test_that("a warning from a whole-block dispatch names the block it came from", {
  test_socket_library()
  lanes <- test_lanes(2L)
  withr::local_options(sibswift.parallel_backend = "psock")
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())
  blocks <- list(1:2, 3:4)
  fun <- function(rows) {
    warning(structure(
      class = c("sibswift_test_warning", "warning", "condition"),
      list(message = paste0("warning-of-block-", rows[[1L]]), call = NULL)
    ))
    sum(rows)
  }
  seen <- list()
  got <- withCallingHandlers(
    .parallel_map_blocks(blocks, fun, lanes),
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  # A block result rides back inside a one-element list and is unwrapped on the
  # way out, so the caller sees one value per block rather than the wrapper.
  expect_identical(got, list(3L, 7L))
  expect_identical(
    vapply(seen, conditionMessage, character(1)),
    c("warning-of-block-1", "warning-of-block-3")
  )
  expect_true(all(vapply(seen, inherits, logical(1), "sibswift_test_warning")))
  # A block is one task of this dispatch, so the position the caller reads is
  # the block's place in the split that stage built.
  expect_identical(
    vapply(seen, function(w) attr(w, "sibswift_task"), numeric(1)),
    c(1, 2)
  )
})

test_that("a wrapped dispatch returns one value per block on either backend", {
  test_socket_library()
  backends <- if (isTRUE(getFromNamespace(".parallel_can_fork", test_pkg_name())())) {
    "fork"
  } else {
    character(0)
  }
  backends <- c(backends, "psock")
  blocks <- list(1:2, 3:5)
  # A block value that is itself a list, with a `NULL` element in it: the
  # wrapper is what keeps that element's place, so a wrapper that called the
  # block's function again instead of the block it was given -- or that dropped
  # a `NULL` -- would show here.
  fun <- function(rows) list(a = sum(rows), b = NULL)
  for (backend in backends) {
    withr::local_options(sibswift.parallel_backend = backend)
    expect_identical(
      .parallel_map_blocks(blocks, fun, 2L),
      list(list(a = 3L, b = NULL), list(a = 12L, b = NULL))
    )
  }
})

test_that("a block dispatch wider than its lanes is refused, not re-split", {
  # One block per task is what makes the merge positional; a caller split wider
  # than the lanes would be split a second time, and one place in the result
  # would then hold several caller blocks instead of one.
  expect_error(
    .parallel_map_blocks(list(1:2, 3:4, 5:6), function(rows) sum(rows), 2L),
    "given 3 blocks for 2 lanes"
  )
})

test_that("a stage's context is sent to the workers once, and later dispatches carry only indices", {
  test_socket_library()
  lanes <- test_lanes(2L)
  withr::local_options(sibswift.parallel_backend = "psock")
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())

  probe <- local({
    marker <- "as sent"
    pkg <- test_pkg_name()
    function(i) {
      held <- getFromNamespace(".parallel_state", pkg)$psock_context
      c(
        marker = marker,
        value = as.character(i),
        key = as.character(held$key)
      )
    }
  })

  before <- state$psock_key
  first <- .parallel_map(1:2, probe, lanes)
  expect_identical(state$psock_key, before + 1L)
  expect_identical(
    vapply(first, function(x) x[["value"]], character(1)),
    c("1", "2")
  )
  expect_identical(
    vapply(first, function(x) x[["marker"]], character(1)),
    c("as sent", "as sent")
  )

  # The same object is the one the workers were sent, so it is sent to nobody
  # again: the key stays, and so does the copy the workers hold -- what changes
  # here after the export does not reach them.
  environment(probe)$marker <- "changed here"
  again <- .parallel_map(1:2, probe, lanes)
  expect_identical(state$psock_key, before + 1L)
  expect_identical(
    vapply(again, function(x) x[["marker"]], character(1)),
    c("as sent", "as sent")
  )
  expect_identical(
    vapply(again, function(x) x[["key"]], character(1)),
    vapply(first, function(x) x[["key"]], character(1))
  )

  # A different object is a context the workers do not have, and it is sent.
  other <- local({
    pkg <- test_pkg_name()
    function(i) {
      held <- getFromNamespace(".parallel_state", pkg)$psock_context
      as.character(held$key)
    }
  })
  bumped <- .parallel_map(1:2, other, lanes)
  expect_identical(state$psock_key, before + 2L)
  expect_false(identical(bumped[[1L]], first[[1L]][["key"]]))
})

test_that("an entry's lane budget is what its axes can fill, and a second entry may widen it", {
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  begin <- getFromNamespace(".parallel_scope_begin", test_pkg_name())
  end <- getFromNamespace(".parallel_scope_end", test_pkg_name())

  outer <- begin(8L, axis_bound = 3L)
  expect_identical(state$lane_budget, 3L)
  # A second entry reached from inside the call (a `strict` assignment runs the
  # reference check) may see a wider axis than the outermost one; the cluster is
  # built once, so the budget is the wider of the two.
  inner <- begin(8L, axis_bound = 7L)
  expect_identical(state$lane_budget, 7L)
  end(inner)
  end(outer)
  expect_identical(state$depth, 0L)

  outer <- begin(2L, axis_bound = 100L)
  expect_identical(state$lane_budget, 2L)
  end(outer)

  outer <- begin(8L, axis_bound = Inf)
  expect_identical(state$lane_budget, 8L)
  end(outer)
  expect_identical(state$depth, 0L)
})

test_that("an interrupted socket call leaves no worker session behind", {
  skip_on_cran()
  skip_on_os("windows")
  test_socket_library()
  lanes <- test_lanes(2L)

  # The probe runs in a process of its own -- the interrupt has to land on a
  # session that is blocked in a socket call, and a test session cannot block
  # itself and still be there to assert anything. It finds the package the way a
  # socket worker does: by name, on the library paths. The paths are forced inside
  # `run()` because a worker is sent the frames of the dispatched call and not
  # this script's global environment, where an unforced name would still be an
  # unevaluated promise pointing at nothing. The block outlasts the interrupt by a
  # wide margin, and the probe marks the file it writes if the call ever returns
  # on its own -- so a pass means the interrupt really landed inside the call
  # rather than the call having finished before it arrived. Ten seconds is the
  # margin: the test sends the interrupt as soon as a worker reports in, which is
  # a fraction of a second after the block starts.
  dir <- tempfile("sibswift-psock-interrupt-")
  dir.create(dir)
  withr::defer(unlink(dir, recursive = TRUE))
  script <- file.path(dir, "run.R")
  master_file <- file.path(dir, "master.pid")
  kid_dir <- file.path(dir, "kids")
  done_file <- file.path(dir, "returned")
  writeLines(
    c(
      sprintf("master_file <- %s", deparse(master_file)),
      sprintf("kid_dir <- %s", deparse(kid_dir)),
      sprintf("done_file <- %s", deparse(done_file)),
      "suppressWarnings(library(sibswift))",
      "if (!exists('.parallel_map', envir = asNamespace('sibswift'), inherits = FALSE)) {",
      "  quit(save = 'no', status = 3L)",
      "}",
      "options(sibswift.parallel_backend = 'psock')",
      "dir.create(kid_dir)",
      "run <- function(lanes, kid_dir, done_file) {",
      "  kid_dir <- force(kid_dir)",
      "  done_file <- force(done_file)",
      "  saved <- sibswift:::.parallel_scope_begin(lanes, axis_bound = lanes)",
      "  on.exit(sibswift:::.parallel_scope_end(saved), add = TRUE)",
      "  invisible(sibswift:::.parallel_map(seq_len(lanes), function(i) {",
      "    worker <- as.character(Sys.getpid())",
      "    writeLines(worker, file.path(kid_dir, worker))",
      "    Sys.sleep(10)",
      "    i",
      "  }, lanes))",
      "  file.create(done_file)",
      "  invisible(NULL)",
      "}",
      "cat(Sys.getpid(), '\\n', sep = '', file = master_file)",
      sprintf("run(%dL, kid_dir, done_file)", lanes)
    ),
    script
  )

  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(script),
    stdout = FALSE,
    stderr = FALSE,
    wait = FALSE,
    env = sprintf(
      "R_LIBS=%s",
      shQuote(paste(.libPaths(), collapse = .Platform$path.sep))
    )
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
  alive <- function(pids) pids[tools::pskill(pids, 0L)]

  deadline <- Sys.time() + 120
  kids <- integer(0)
  while (length(kids) < lanes && Sys.time() < deadline &&
    length(alive(master)) > 0L) {
    Sys.sleep(0.25)
    if (dir.exists(kid_dir)) {
      kids <- unique(as.integer(list.files(kid_dir)))
    }
  }
  skip_if_not(length(kids) >= min(2L, lanes), "the probe never started a worker")

  tools::pskill(master, tools::SIGINT)

  # Both the worker sessions and the interrupted session itself have to go. The
  # release waits for a worker to finish the block it is inside -- a socket worker
  # cannot be stopped mid-task, and the wait is what keeps the stopping honest:
  # the cluster is gone when the call's cleanup returns, rather than a moment
  # later. That makes the wait here as long as the block, so the check polls
  # rather than resting on one fixed pause, and it waits on the session as well so
  # that a slow exit is caught here instead of leaving a process behind on a
  # shared host.
  deadline <- Sys.time() + 120
  while (Sys.time() < deadline &&
    (length(alive(kids)) > 0L || length(alive(master)) > 0L)) {
    Sys.sleep(0.25)
  }
  expect_false(file.exists(done_file))
  expect_identical(alive(kids), integer(0))
  expect_identical(alive(master), integer(0))
})
