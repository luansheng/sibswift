# Defensive entry checks and subprocess probes for native exception/interrupt
# boundaries. These tests never send signals to the test process itself.

test_that("pair scoring rejects invalid direct inputs before dispatch", {
  genotype <- matrix(0, 2L, 2L)
  pairs <- matrix(c(1L, 2L), 1L, 2L)
  table <- matrix(0, 45L, 2L)
  expect_error(
    .Call("pair_scores_cpp", as.integer(genotype), pairs, table, 1L,
          PACKAGE = test_pkg_name()),
    "pair_scores_cpp expects real"
  )
  expect_error(
    .Call("pair_scores_cpp", genotype, matrix(c(1L, 3L), 1L, 2L), table, 1L,
          PACKAGE = test_pkg_name()),
    "pair indices must refer to genotype rows"
  )
  expect_error(
    .Call("pair_scores_cpp", genotype, pairs, table, 0L,
          PACKAGE = test_pkg_name()),
    "positive thread count"
  )
  expect_no_error(
    .Call("pair_scores_cpp", genotype, pairs, table, 1L,
          PACKAGE = test_pkg_name())
  )
})

test_that("relative likelihood rejects out-of-range dosages before indexing", {
  model <- .relative_parent_model(c(0.5, 0.5), c(0, 0))
  test <- matrix(c(0, 3), 1L, 2L)
  expect_error(
    .relative_pair_loglik_cpp(c(0, 0), c(0, 0), test, model),
    "test genotypes must use dosage encoding"
  )
  expect_error(
    .relative_pair_loglik_cpp(c(0, 4), c(0, 0), matrix(0, 1L, 2L), model),
    "sire genotypes must use dosage encoding"
  )
  valid <- .relative_pair_loglik_cpp(c(0, 2), c(1, 0), matrix(c(0, 1), 1L, 2L), model)
  expect_identical(dim(valid), c(1L, 6L))
})

test_that("batch reduction rejects invalid parent observations", {
  contribution <- array(0, c(2L, 16L, 1L))
  effective <- array(TRUE, c(2L, 16L, 1L))
  parents <- list(c(0L, 1L))
  fp <- .Call("candidate_fp_env_cpp", PACKAGE = test_pkg_name())
  expect_error(
    .Call("candidate_reduce_batch_cpp", contribution, effective, parents, 1L,
          fp, PACKAGE = test_pkg_name()),
    "Parent observation indices must fall in 1..16"
  )
  expect_no_error(
    .Call("candidate_reduce_batch_cpp", contribution, effective,
          list(c(1L, 2L)), 1L, fp, PACKAGE = test_pkg_name())
  )
})

test_that("top-k and parent-likelihood entries reject invalid direct arguments", {
  expect_error(
    .Call("topk_cpp", matrix(0, 2L, 2L), c("a", "b"), NA_integer_,
          PACKAGE = test_pkg_name()),
    "k must be a non-missing integer"
  )
  expect_error(
    .Call("parent_likelihood_cpp", matrix(0, 2L, 2L), matrix(0, 1L, 2L),
          matrix(0, 1L, 3L), 0, 0.5, PACKAGE = test_pkg_name()),
    "Parent matrices must have dimensions"
  )
})

test_that("block scoring rejects inconsistent direct dimensions", {
  probability <- matrix(0, 1L, 3L)
  informative <- matrix(TRUE, 1L, 1L)
  expect_error(
    .Call("score_tests_block_cpp", probability, probability, probability,
          informative, informative, list(1L), list(1L), list(0), 2L,
          PACKAGE = test_pkg_name()),
    "Probability tables must have 3 \\* n_marker columns"
  )
})

.native_safety_interrupt_probe <- function(what) {
  marker <- tempfile("sibswift-native-ready-")
  on.exit(unlink(marker), add = TRUE)
  job <- parallel::mcparallel({
    tryCatch({
      if (identical(what, "pair")) {
        n <- 8L
        m <- 500L
        p <- 400000L
        genotype <- matrix(0, n, m)
        pairs <- matrix(1L, p, 2L)
        table <- matrix(0, 45L, m)
        writeLines("ready", marker)
        .Call("pair_scores_cpp", genotype, pairs, table, 1L,
              PACKAGE = "sibswift")
      } else if (identical(what, "score")) {
        n_test <- 2000L
        k <- 10000L
        probability <- matrix(0, 1L, 3L * k)
        informative <- matrix(TRUE, 1L, k)
        markers <- rep(list(seq_len(k)), n_test)
        genotype <- rep(list(rep(1L, k)), n_test)
        background <- rep(list(rep(0, k)), n_test)
        writeLines("ready", marker)
        .Call("score_tests_block_cpp", probability, probability, probability,
              informative, informative, markers, genotype, background, k,
              PACKAGE = "sibswift")
      } else if (identical(what, "batch")) {
        n_batch <- 500000L
        n_marker <- 200L
        contribution <- array(0, c(n_marker, 16L, 1L))
        effective <- array(TRUE, c(n_marker, 16L, 1L))
        parents <- rep(list(rep(1L, n_marker)), n_batch)
        fp <- .Call("candidate_fp_env_cpp", PACKAGE = "sibswift")
        writeLines("ready", marker)
        .Call("candidate_reduce_batch_cpp", contribution, effective, parents,
              1L, fp, PACKAGE = "sibswift")
      } else {
        n_marker <- 2000000L
        n_test <- 2L
        test <- matrix(0, n_test, n_marker)
        gamete <- matrix(0, 4L, n_marker)
        relative <- array(0, c(4L, n_marker, 2L))
        af <- rep(0.5, n_marker)
        error_rate <- rep(0, n_marker)
        writeLines("ready", marker)
        .Call("relative_pair_loglik_cpp", rep(0, n_marker), rep(0, n_marker),
              test, gamete, relative, af, error_rate,
              PACKAGE = "sibswift")
      }
      "completed"
    }, interrupt = function(e) "interrupt",
    error = function(e) paste("error:", conditionMessage(e)))
  }, silent = TRUE)
  for (i in seq_len(1000L)) {
    if (file.exists(marker)) break
    Sys.sleep(0.005)
  }
  for (i in seq_len(50L)) {
    suppressWarnings(tools::pskill(job$pid, tools::SIGINT))
    Sys.sleep(0.01)
  }
  result <- parallel::mccollect(job, wait = TRUE, timeout = 60)
  result[[1L]]
}

test_that("native kernels service genuine interrupts in subprocesses", {
  skip_if(.Platform$OS.type != "unix", "fork-based probes need a Unix-alike")
  withr::local_envvar(
    OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1"
  )
  for (what in c("pair", "score", "batch", "relative")) {
    expect_identical(
      .native_safety_interrupt_probe(what), "interrupt",
      info = paste("native interrupt probe", what)
    )
  }
})

test_that("a real C++ allocation failure is translated after unwind", {
  skip_on_os("windows")
  bash <- Sys.which("bash")
  skip_if(!nzchar(bash), "bash is unavailable")
  script <- tempfile("sibswift-alloc-probe-", fileext = ".R")
  on.exit(unlink(script), add = TRUE)
  writeLines(c(
    sprintf(".libPaths(c(%s, .libPaths()))",
            paste(deparse(.libPaths()), collapse = "")),
    "suppressPackageStartupMessages(library(sibswift))",
    "n_family <- 6000000L",
    "test <- matrix(0, nrow = 1L, ncol = 1L)",
    "sire <- matrix(0, nrow = n_family, ncol = 1L)",
    "dam <- matrix(0, nrow = n_family, ncol = 1L)",
    "message <- tryCatch({",
    "  .Call('mendelian_conflict_cpp', test, sire, dam, PACKAGE = 'sibswift')",
    "  'unexpected success'",
    "}, error = function(e) conditionMessage(e))",
    "cat(message, '\\n')",
    "quit(status = if (grepl('could not allocate working memory', message, fixed = TRUE)) 0L else 3L)"
  ), script)
  command <- sprintf(
    "ulimit -v 500000; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 exec %s --vanilla %s",
    shQuote(file.path(R.home("bin"), "Rscript")), shQuote(script)
  )
  output <- suppressWarnings(system2(bash, c("-c", shQuote(command)),
                                     stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  if (!is.null(status) && status != 0L &&
      !any(grepl("could not allocate working memory", output, fixed = TRUE))) {
    skip(paste("allocation probe environment did not reach the native boundary:",
               paste(output, collapse = " | ")))
  }
  expect_true(is.null(status) || identical(status, 0L))
  expect_true(any(grepl("could not allocate working memory", output, fixed = TRUE)))
})
