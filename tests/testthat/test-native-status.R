# Native acceleration status is diagnostic only: it must never make a public
# analysis fail, and it must explain why the R path was retained.

test_that("reconstruction records native status without changing results", {
  g <- matrix(
    rep(c(0L, 1L, 2L), 4L), 3L,
    dimnames = list(c("A", "B", "C"), paste0("M", 1:4))
  )
  x <- suppressMessages(suppressWarnings(
    sibswift_reconstruct_sibs(g, verbose = FALSE)
  ))
  status <- x$params$native_status
  expect_type(status, "list")
  expect_named(status, c(
    "requested", "dispatch", "reason", "certified", "warning",
    "compile_fp_safe", "external_tools", "openblas_coretype", "profile",
    "probes"
  ))
  expect_true(status$requested %in% c("auto", "cpp", "R"))
  expect_true(status$dispatch %in% c("R", "cpp_fs_reduction"))
  expect_type(status$certified, "logical")
  expect_type(status$compile_fp_safe, "logical")
  expect_named(status$external_tools$found, c("sha256sum", "strings", "objdump"))
  expect_true(is.character(status$reason) && nzchar(status$reason))
  expect_named(status$probes, c("reduction", "pair", "split"))
  expect_true(is.character(status$openblas_coretype))
})

test_that("assignment records candidate and H3 native status", {
  sim <- simulate_sibswift_data(
    n_families = 2, n_snps = 60, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, seed = 601
  )
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  result <- suppressMessages(sibswift_assign(
    sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
    error_rate = 0, backend = "R", n_cores = 1L
  ))
  status <- result$params$native_status
  expect_named(status, c("compile_fp_safe", "external_tools", "candidate", "h3"))
  expect_named(status$candidate, c("option", "qualified", "reason"))
  expect_named(status$h3, c("option", "qualified", "reasons"))
})

test_that("missing external inspection tools are reported, not fatal", {
  withr::local_envvar(PATH = tempdir())
  status <- .native_tool_status()
  expect_false(any(status$found))
  expect_setequal(status$missing, .native_tool_names)
  expect_true(all(nzchar(status$missing)))
})

test_that("reconstruction still runs and reports missing tools", {
  g <- matrix(
    rep(c(0L, 1L, 2L), 4L), 3L,
    dimnames = list(c("A", "B", "C"), paste0("M", 1:4))
  )
  withr::local_envvar(PATH = tempdir())
  x <- suppressMessages(suppressWarnings(sibswift_reconstruct_sibs(
    g, verbose = FALSE, n_cores = 1L
  )))
  expect_true(is.data.frame(x$membership))
  expect_setequal(x$params$native_status$external_tools$missing,
                  .native_tool_names)
})
