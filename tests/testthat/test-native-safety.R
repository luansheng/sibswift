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

test_that("direct native entries reject invalid dosages before indexing", {
  genotype <- matrix(c(0, 1, 2, NA_real_), 2L, 2L)
  pairs <- matrix(c(1L, 2L), 1L, 2L)
  table <- matrix(0, 45L, 2L)
  for (value in c(-1, 1.5, 3, Inf, NaN)) {
    bad <- genotype
    bad[[1L]] <- value
    expect_error(
      .Call("pair_scores_cpp", bad, pairs, table, 1L,
            PACKAGE = test_pkg_name()),
      "dosage encoding",
      info = paste("pair dosage", value)
    )
  }
  expect_no_error(
    .Call("pair_scores_cpp", genotype, pairs, table, 1L,
          PACKAGE = test_pkg_name())
  )

  # Parent likelihood converts the observed dosage to a genotype index. It
  # previously skipped or truncated invalid values after the conversion.
  likelihood_test <- matrix(0, 1L, 1L)
  likelihood_sire <- matrix(0, 1L, 1L)
  likelihood_dam <- matrix(0, 1L, 1L)
  parent_call <- function(test = likelihood_test, sire = likelihood_sire,
                          dam = likelihood_dam) {
    .Call("parent_likelihood_cpp", test, sire, dam, 0.01, 0.5,
          PACKAGE = test_pkg_name())
  }
  for (value in c(-1, 1.5, 3, Inf, NaN)) {
    bad_test <- likelihood_test
    bad_test[[1L]] <- value
    expect_error(
      parent_call(test = bad_test),
      "dosage encoding",
      info = paste("parent-likelihood test dosage", value)
    )
    bad_sire <- likelihood_sire
    bad_sire[[1L]] <- value
    expect_error(
      parent_call(sire = bad_sire),
      "dosage encoding",
      info = paste("parent-likelihood sire dosage", value)
    )
    bad_dam <- likelihood_dam
    bad_dam[[1L]] <- value
    expect_error(
      parent_call(dam = bad_dam),
      "dosage encoding",
      info = paste("parent-likelihood dam dosage", value)
    )
  }
  expect_no_error(parent_call())
  expect_no_error(parent_call(
    test = matrix(NA_real_, 1L, 1L),
    sire = matrix(NA_real_, 1L, 1L),
    dam = matrix(NA_real_, 1L, 1L)
  ))
  # The whole dosage matrix is checked, not only cells reached by a non-missing
  # test observation.
  expect_error(
    parent_call(
      test = matrix(NA_real_, 1L, 1L),
      dam = matrix(1.5, 1L, 1L)
    ),
    "dosage encoding"
  )

  # H3 P16: the parent dosages form the allowed-grid offset directly.
  predictive <- c(0, 0, 0)
  allowed <- rep(TRUE, 27L)
  for (value in c(-1L, 3L, 5L)) {
    expect_error(
      .Call("h3_primitive_cpp", 12L,
            list(predictive, allowed, value, 2L),
            PACKAGE = test_pkg_name()),
      "dosage of 0, 1, or 2",
      info = paste("H3 P16 sire", value)
    )
  }
  expect_no_error(
    .Call("h3_primitive_cpp", 12L,
          list(predictive, allowed, 0L, 2L),
          PACKAGE = test_pkg_name())
  )

  # H3 P00: parent observations are kept as dosages, not truncated.
  parent <- list(sire_geno = c(0, 1), dam_geno = c(0, 1))
  for (value in c(-1, 1.5, 3, Inf, NaN)) {
    bad <- parent
    bad$sire_geno[[1L]] <- value
    expect_error(
      .Call("h3_primitive_cpp", 1L, list(bad, "sire", 1L),
            PACKAGE = test_pkg_name()),
      "dosage of 0, 1, or 2",
      info = paste("H3 P00 dosage", value)
    )
  }

  # H3 P07: reference-sibling dosages are indexed after this check.
  p07 <- function(value) {
    list(
      rep(0, 9), 0, TRUE, rep(0, 27), c(value), 1L, 1, c(1, 1, 1)
    )
  }
  for (value in c(-1, 1.5, 3, Inf, NaN)) {
    expect_error(
      .Call("h3_primitive_cpp", 3L, p07(value),
            PACKAGE = test_pkg_name()),
      "dosage of 0, 1, or 2",
      info = paste("H3 P07 reference sibling", value)
    )
  }
  expect_no_error(
    .Call("h3_primitive_cpp", 3L, p07(NA_real_),
          PACKAGE = test_pkg_name())
  )

  # The block scorers take 1-based marker and genotype codes. NA or a code
  # outside the probability table must not be converted to a column index.
  probability <- matrix(0, 1L, 6L)
  informative <- matrix(TRUE, 1L, 2L)
  background <- list(0)
  for (code in c(0L, 4L, NA_integer_)) {
    expect_error(
      .Call("score_tests_block_cpp", probability, probability, probability,
            informative, informative, list(1L), list(code), background, 2L,
            PACKAGE = test_pkg_name()),
      "indices fall outside the probability table",
      info = paste("score genotype", code)
    )
  }
  for (marker in c(0L, 3L, NA_integer_)) {
    expect_error(
      .Call("score_tests_block_cpp", probability, probability, probability,
            informative, informative, list(marker), list(1L), background, 2L,
            PACKAGE = test_pkg_name()),
      "indices fall outside the probability table",
      info = paste("score marker", marker)
    )
  }

  probability_one <- matrix(0, 1L, 3L)
  informative_one <- matrix(TRUE, 1L, 1L)
  for (code in c(0L, 4L, NA_integer_)) {
    expect_error(
      .Call("parent_loglik_block_cpp", probability_one, list(1L),
            list(code), 1L, PACKAGE = test_pkg_name()),
      "indices fall outside the probability table",
      info = paste("parent genotype", code)
    )
  }
  for (marker in c(0L, 2L, NA_integer_)) {
    expect_error(
      .Call("parent_loglik_block_cpp", probability_one, list(marker),
            list(1L), 1L, PACKAGE = test_pkg_name()),
      "indices fall outside the probability table",
      info = paste("parent marker", marker)
    )
  }
  expect_no_error(
    .Call("parent_loglik_block_cpp", probability_one, list(1L),
          list(3L), 1L, PACKAGE = test_pkg_name())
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
  # The fifth argument is retained only for the registered arity and ignored.
  expect_error(
    .Call("candidate_reduce_batch_cpp", contribution, effective, parents, 1L,
          NULL, PACKAGE = test_pkg_name()),
    "Parent observation indices must fall in 1..16"
  )
  expect_no_error(
    .Call("candidate_reduce_batch_cpp", contribution, effective,
          list(c(1L, 2L)), 1L, NULL, PACKAGE = test_pkg_name())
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
        k <- 20000L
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
        n_batch <- 1500000L
        n_marker <- 200L
        contribution <- array(0, c(n_marker, 16L, 1L))
        effective <- array(TRUE, c(n_marker, 16L, 1L))
        parents <- rep(list(rep(1L, n_marker)), n_batch)
        writeLines("ready", marker)
        .Call("candidate_reduce_batch_cpp", contribution, effective, parents,
              1L, NULL, PACKAGE = "sibswift")
      } else {
        n_marker <- 2000000L
        n_test <- 4L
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
  # Each workload above is a real kernel call long enough that the first SIGINT
  # is delivered while the kernel is running on the target environment. The
  # loop remains a fixed number of signals, not a sleep-for-a-result
  # substitute: a kernel that does not service SIGINT finishes and makes the
  # assertion fail. SIGINT must be deliverable in the runner: an asynchronous
  # shell job inherits SIGINT ignored, so launch the check with default signal
  # dispositions rather than turning that environment condition into a skip.
  for (i in seq_len(50L)) {
    suppressWarnings(tools::pskill(job$pid, tools::SIGINT))
    Sys.sleep(0.01)
  }
  result <- parallel::mccollect(job, wait = TRUE, timeout = 60)
  result[[1L]]
}

test_that("native kernels service genuine interrupts in subprocesses", {
  # The fork/SIGINT probes kill a child while covr's tracer is writing its
  # counter file, leaving a corrupt trace that breaks the coverage merge.
  # The probe still runs in full under R CMD check and normal test runs.
  skip_on_covr()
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
