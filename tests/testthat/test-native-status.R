# Native acceleration status is diagnostic only: it must never make a public
# analysis fail, and it must report the requested and actual backends.

test_that("reconstruction records native status without changing results", {
  g <- matrix(
    rep(c(0L, 1L, 2L), 4L), 3L,
    dimnames = list(c("A", "B", "C"), paste0("M", 1:4))
  )
  x <- suppressMessages(suppressWarnings(
    reconstruct_sibships(g, verbose = FALSE)
  ))
  status <- x$params$native_status
  expect_type(status, "list")
  expect_named(status, c(
    "requested", "dispatch", "reason", "certified", "warning",
    "compile_fp_safe", "components", "calls"
  ))
  expect_true(status$requested %in% c("cpp", "R"))
  expect_true(status$dispatch %in% c("R", "cpp_fs_reduction"))
  expect_type(status$certified, "logical")
  expect_type(status$compile_fp_safe, "logical")
  expect_true(is.character(status$reason) && nzchar(status$reason))
  expect_named(status$components, c("reduction", "pair", "split"))
  expect_named(status$calls, c("reduction", "pair", "split"))
  expect_named(
    status$components$reduction,
    c("eligible", "reason", "dispatch", "calls", "fallback")
  )
})

test_that("assignment records candidate and H3 native status", {
  sim <- simulate_sibship_data(
    n_families = 2, n_snps = 60, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, seed = 601
  )
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
    error_rate = 0, backend = "R", n_cores = 1L
  ))
  status <- result$params$native_status
  expect_named(status, c("compile_fp_safe", "candidate", "h3"))
  expect_named(status$candidate, c(
    "requested", "dispatch", "eligible", "batch_eligible", "reason",
    "symbol_available", "batch_symbol_available", "compile_fp_safe",
    "counts_scope", "cpp_calls", "batch_calls"
  ))
  expect_identical(status$candidate$counts_scope, "run")
  expect_identical(status$candidate$requested, "cpp")
  expect_true(status$candidate$dispatch %in% c("cpp_candidate", "R"))
  expect_true(is.logical(status$candidate$eligible))
  expect_true(is.character(status$candidate$reason) &&
                nzchar(status$candidate$reason))
  expect_true(is.logical(status$candidate$symbol_available))
  expect_true(is.logical(status$candidate$compile_fp_safe))
  expect_named(status$h3, c(
    "requested", "dispatch", "eligible", "reason", "reasons",
    "symbol_available", "compile_fp_safe", "counts_scope", "builds",
    "assembly", "full", "fallback", "r"
  ))
  expect_identical(status$h3$counts_scope, "run")
  expect_identical(status$h3$requested, "auto")
  expect_identical(status$h3$dispatch, "cpp_h3")
  expect_true(status$h3$eligible)
  expect_true(is.character(status$h3$reason) && nzchar(status$h3$reason))
  expect_true(is.logical(status$h3$symbol_available))
  expect_true(is.logical(status$h3$compile_fp_safe))
})

test_that("H3 status changes neither prompts nor build counts", {
  status_fn <- getFromNamespace(".h3_native_status", test_pkg_name())
  counters <- getFromNamespace(".h3_status", test_pkg_name())
  reset <- getFromNamespace(".h3_reset", test_pkg_name())
  reset()
  before <- counters()
  messages <- character()
  withCallingHandlers(
    status <- status_fn(),
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  after <- counters()
  expect_length(messages, 0L)
  expect_identical(after$builds, before$builds)
  expect_identical(after$assembly, before$assembly)
  expect_identical(after$full, before$full)
  expect_identical(after$fallback, before$fallback)
  expect_identical(after$r, before$r)
  expect_identical(status$builds, before$builds)
  expect_identical(status$r, before$r)
  expect_identical(status$counts_scope, "session")
})

test_that("candidate status changes neither prompts nor call counts", {
  status_fn <- getFromNamespace(".candidate_native_status", test_pkg_name())
  counters <- getFromNamespace(".cand_kernel_status", test_pkg_name())
  reset <- getFromNamespace(".cand_kernel_reset", test_pkg_name())
  reset()
  before <- counters()
  messages <- character()
  withCallingHandlers(
    status <- status_fn(),
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  after <- counters()
  expect_length(messages, 0L)
  expect_identical(after$cpp_calls, before$cpp_calls)
  expect_identical(after$batch_calls, before$batch_calls)
  expect_identical(status$cpp_calls, before$cpp_calls)
  expect_identical(status$batch_calls, before$batch_calls)
  expect_identical(status$counts_scope, "session")
})

test_that("assignment native counters are run-scoped and reproducible", {
  cand_reset <- getFromNamespace(".cand_kernel_reset", test_pkg_name())
  h3_reset <- getFromNamespace(".h3_reset", test_pkg_name())
  h3_status <- getFromNamespace(".h3_status", test_pkg_name())
  cand_reset()
  h3_reset()
  sim <- simulate_sibship_data(
    n_families = 2, n_snps = 60, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, seed = 602
  )
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  run <- function() {
    suppressWarnings(suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
      error_rate = 0, backend = "R", n_cores = 1L
    )))
  }

  first <- run()
  after_first <- h3_status()
  second <- run()
  after_second <- h3_status()

  first_status <- first$params$native_status
  second_status <- second$params$native_status
  expect_identical(first_status$candidate$counts_scope, "run")
  expect_identical(first_status$h3$counts_scope, "run")
  expect_gt(first_status$h3$builds, 0L)
  expect_identical(second_status$h3$builds, first_status$h3$builds)
  # The public counters equal the first call's session delta and do not grow
  # with the session, while the internal session totals do.
  expect_identical(after_first$builds, first_status$h3$builds)
  expect_gt(after_second$builds, after_first$builds)
  expect_identical(
    after_second$builds,
    after_first$builds + second_status$h3$builds
  )
  expect_identical(second, first)
  expect_identical(second$params, first$params)
  expect_identical(second$assignment, first$assignment)
  expect_identical(second$topk, first$topk)
})
