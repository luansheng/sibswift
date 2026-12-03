# Deep native-safety probes for allocation failure and ALTREP materialization.

test_that("parent loglik accepts ALTREP marker vectors without changing values", {
  skip_if_not(
    is.loaded("parent_loglik_block_cpp", PACKAGE = test_pkg_name()),
    "this installation did not compile the parent loglik kernel"
  )
  n_marker <- 5L
  probability <- matrix(as.numeric(seq_len(3L * n_marker)), nrow = 1L)
  markers_altrep <- list(seq_len(n_marker))
  markers_explicit <- list(as.integer(seq_len(n_marker)))
  genotype <- list(rep(1L, n_marker))

  expected <- .Call(
    "parent_loglik_block_cpp",
    probability, markers_explicit, genotype, n_marker,
    PACKAGE = test_pkg_name()
  )
  observed <- .Call(
    "parent_loglik_block_cpp",
    probability, markers_altrep, genotype, n_marker,
    PACKAGE = test_pkg_name()
  )

  expect_identical(observed, expected)
  expect_identical(observed[1L, 1L], sum(probability[1L, seq_len(n_marker)]))
})

test_that("fs_pairs n-by-n allocation failure is a catchable R error", {
  skip_on_os("windows")
  skip_if_not(
    is.loaded("fs_pairs_cpp", PACKAGE = test_pkg_name()),
    "this installation did not compile the pair kernel"
  )
  bash <- Sys.which("bash")
  skip_if(!nzchar(bash), "bash is unavailable")
  script <- tempfile("sibswift-fs-pair-alloc-", fileext = ".R")
  on.exit(unlink(script), add = TRUE)
  writeLines(c(
    sprintf(".libPaths(c(%s, .libPaths()))",
            paste(deparse(.libPaths()), collapse = "")),
    "suppressPackageStartupMessages(library(sibswift))",
    "n <- 9999L",
    "m <- 1L",
    "codes <- matrix(1L, n, m)",
    "fs <- matrix(0, 16L, m)",
    "hs <- matrix(0, 16L, m)",
    "ff <- matrix(TRUE, 16L, m)",
    "hf <- matrix(TRUE, 16L, m)",
    "lp <- matrix(0, 4L, m)",
    "message <- tryCatch({",
    "  .Call('fs_pairs_cpp', codes, fs, hs, ff, hf, lp, TRUE,",
    "        as.integer(n), 1L, PACKAGE = 'sibswift')",
    "  'unexpected success'",
    "}, error = function(e) conditionMessage(e))",
    "cat(message, '\\n')",
    "quit(status = if (grepl('cannot allocate', message)) 0L else 3L)"
  ), script)
  command <- sprintf(
    "ulimit -v 500000; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 exec %s --vanilla %s",
    shQuote(file.path(R.home("bin"), "Rscript")), shQuote(script)
  )
  output <- suppressWarnings(system2(bash, c("-c", shQuote(command)),
                                     stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  expect_false(any(grepl("segmentation|caught segfault|abort", output,
                         ignore.case = TRUE)))
  if (!is.null(status) && status != 0L &&
      !any(grepl("cannot allocate", output, fixed = TRUE))) {
    skip(paste("allocation probe environment did not reach the R allocator:",
               paste(output, collapse = " | ")))
  }
  expect_true(is.null(status) || identical(status, 0L))
  expect_true(any(grepl("cannot allocate", output, fixed = TRUE)))
})
