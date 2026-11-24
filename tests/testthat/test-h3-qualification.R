# T5 subset: in-package regression for build qualification, record reading and
# entry selection.
#
# This file covers cases that can be constructed directly inside the package:
# default values, unknown values, the not-yet-connected full stage, calls
# without a reference check cache, record-path options, field-by-field record reading and
# modification, live reading of the run-time `matprod` option, addressing range
# and compute masks. The extended development proof matrix additionally covers
# end-to-end builds with missing records and incorrect values.

h3_qualification_tamper <- function(path, field, value) {
  lines <- readLines(path)
  lines <- sub(paste0("^", field, ":.*$"), paste0(field, ": ", value), lines)
  writeLines(lines, path)
}

test_that("the default backend is the original R path", {
  withr::local_options(list(sibswift.h3_family_model = NULL))
  fixture <- h3_test_fixture(2L, 3L)
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  default <- h3_test_build(fixture, backend = NULL, cache = h3_test_cache())
  expect_identical(default$status$r, 1L)
  expect_identical(default$status$assembly, 0L)
  expect_null(default$status$reasons)
  expect_h3_model_same(reference$model, default$model)
})

test_that("an unknown backend value is refused with its own reason", {
  withr::local_options(list(sibswift.h3_family_model = "bogus"))
  fixture <- h3_test_fixture(2L, 3L)
  declined <- h3_test_build(fixture, backend = NULL, cache = h3_test_cache())
  expect_identical(declined$status$r, 1L)
  expect_true(any(grepl("unknown value", declined$status$reasons)))
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  expect_h3_model_same(reference$model, declined$model)
})

test_that("the static gate separates each refusal condition", {
  expect_match(
    .h3_static_stage("bogus", 2L, 3L, 0L),
    "unknown value"
  )
  expect_identical(.h3_static_stage("r", 2L, 3L, 0L), "")
  # The second stage shares the same static gate as the first: it likewise
  # accepts only builds with a reference check cache.
  expect_match(
    .h3_static_stage("full", 2L, 3L, 0L, cache_active = FALSE),
    "outside the reference check's cached build path"
  )
  # A call without a reference check cache is stopped before "whether the kernel is
  # loaded", so this item holds on any machine and does not depend on the
  # kernel.
  expect_match(
    .h3_static_stage("assembly", 2L, 3L, 0L, cache_active = FALSE),
    "outside the reference check's cached build path"
  )
  if (is.loaded("h3_family_model_cpp", PACKAGE = test_pkg_name())) {
    expect_match(
      .h3_static_stage("assembly", 0L, 3L, 0L, cache_active = TRUE),
      "empty"
    )
    expect_null(
      .h3_static_stage("assembly", 2L, 3L, 0L, cache_active = TRUE)
    )
    limit <- .cand_kernel_xlen_max()
    if (is.finite(limit)) {
      too_wide <- ceiling(limit / 9) + 1
      expect_match(
        .h3_static_stage("assembly", too_wide, 1L, 0L,
                              cache_active = TRUE),
        "addressable"
      )
    }
  }
})

test_that("the compute mask and the addressable range follow the stated rules", {
  expect_identical(.h3_compute_mask(NULL, 3L), c(TRUE, TRUE, TRUE))
  expect_identical(
    .h3_compute_mask(c(FALSE, TRUE, FALSE), 3L),
    c(TRUE, FALSE, TRUE)
  )
  # When one cell cannot be read, the whole column is treated as "must
  # recompute"; NA is not taken as a hit.
  expect_identical(.h3_compute_mask(c(NA, TRUE), 2L), c(TRUE, TRUE))

  expect_true(.h3_range_ok(2L, 3L, 1L))
  limit <- .cand_kernel_xlen_max()
  if (is.finite(limit)) {
    expect_false(.h3_range_ok(ceiling(limit / 9) + 1, 1L, 0L))
  } else {
    expect_false(.h3_range_ok(2L, 3L, 1L))
  }
})

test_that("the record path option is honoured and a bad value is not replaced", {
  dll <- .cand_kernel_dll_path()
  testthat::skip_if(
    length(dll) != 1L || is.na(dll) || !nzchar(dll),
    "no loaded shared object"
  )
  withr::local_options(list(sibswift.h3_family_model_record = NULL))
  expect_identical(
    .h3_record_path(),
    file.path(dirname(dll), "h3-family-model-record.dcf")
  )
  withr::local_options(
    list(sibswift.h3_family_model_record = "/tmp/h3-does-not-exist.dcf")
  )
  expect_identical(
    .h3_record_path(),
    "/tmp/h3-does-not-exist.dcf"
  )
  # Explicitly given but not a usable path: treat as "cannot confirm" and do not
  # read the installed copy.
  for (bad in list("", NA_character_, c("a", "b"), 42)) {
    withr::local_options(list(sibswift.h3_family_model_record = bad))
    expect_identical(.h3_record_path(), "")
  }
})

test_that("the build record is read back field by field and tampering is caught", {
  path <- h3_test_record()
  testthat::skip_if(is.null(path), "no loaded shared object")
  withr::defer(unlink(path))

  record <- .h3_record(path)
  expect_identical(names(record), .h3_record_fields)
  expect_identical(record$record_format, "aapa-h3-family-model-record-1")
  expect_identical(record$proof_version, "h3-family-model-proof-2")
  expect_identical(
    record$proof_scope,
    "P00,P06,P07,P08,P09,P10,P11,P12,P13,P14,P15,P16"
  )
  expect_identical(record$matprod, "default")

  reasons <- function(value) {
    paste(.h3_build(value), collapse = "; ")
  }
  bad <- record
  bad$record_format <- "other-format"
  expect_match(reasons(bad), "no H3 build record")
  bad <- record
  bad$proof_version <- "other-proof"
  expect_match(reasons(bad), "proof version or scope")
  bad <- record
  bad$proof_scope <- "P06"
  expect_match(reasons(bad), "proof version or scope")
  bad <- record
  bad$matprod <- "internal"
  expect_match(reasons(bad), "matprod")
  bad <- record
  bad$kernel_sha256 <- strrep("0", 64L)
  expect_match(reasons(bad), "digest does not match")
  bad <- record[setdiff(names(record), "kernel_sha256")]
  expect_match(reasons(bad), "digest does not match")

  expect_null(.h3_record(tempfile(fileext = ".dcf")))
  empty <- tempfile(fileext = ".dcf")
  writeLines(character(0), empty)
  withr::defer(unlink(empty))
  expect_null(.h3_record(empty))
})

test_that("a record written for this build qualifies it when the identity matches", {
  path <- h3_test_record()
  testthat::skip_if(is.null(path), "no loaded shared object")
  withr::defer(unlink(path))
  withr::local_options(
    list(sibswift.h3_family_model_record = path, matprod = "default")
  )
  .h3_reset()
  verdict <- .h3_qualify(
    .h3_admission(), .cand_kernel_fp_env()
  )
  identity_ok <- length(.cand_kernel_id_configs(
    .cand_kernel_r_identity()
  )) > 0L
  fp_ok <- .cand_kernel_fp_ok(.cand_kernel_fp_env())
  if (identity_ok && fp_ok) {
    expect_true(verdict$qualified)
  } else {
    expect_false(verdict$qualified)
  }
})

test_that("compile-time unsafe floating point disables H3 admission", {
  entry <- list(static = character())
  testthat::local_mocked_bindings(
    .h3_compile_fp_safe = function() FALSE,
    .package = test_pkg_name()
  )
  verdict <- .h3_qualify(entry, .cand_kernel_fp_env())
  expect_false(verdict$qualified)
  expect_true(any(grepl("compiled with relaxed", verdict$reasons)))
})

test_that("the runtime matprod reading is taken on every entry", {
  path <- h3_test_record()
  testthat::skip_if(is.null(path), "no loaded shared object")
  withr::defer(unlink(path))
  withr::local_options(list(sibswift.h3_family_model_record = path))
  .h3_reset()
  clean <- .h3_qualify(
    .h3_admission(), .cand_kernel_fp_env()
  )
  expect_false(any(grepl("matprod", clean$reasons)))
  # The item in the record is unchanged; what changes is the run-time value:
  # the next entry must be stopped, without relying on a cache.
  withr::local_options(list(matprod = "internal"))
  changed <- .h3_qualify(
    .h3_admission(), .cand_kernel_fp_env()
  )
  expect_true(any(grepl("matprod", changed$reasons)))
})

test_that("a builder call without the reference check cache stays on the R path", {
  fixture <- h3_test_fixture(2L, 3L)
  reference <- h3_test_build(fixture, "r", cache = NULL)
  requested <- h3_test_build(fixture, "assembly", cache = NULL)
  expect_identical(requested$status$r, 1L)
  expect_identical(requested$status$assembly, 0L)
  expect_true(any(grepl(
    "outside the reference check's cached build path", requested$status$reasons
  )))
  expect_h3_model_same(reference$model, requested$model)
})

test_that("a build record with a wrong digest is refused before the build", {
  path <- h3_test_record()
  testthat::skip_if(is.null(path), "no loaded shared object")
  withr::defer(unlink(path))
  h3_qualification_tamper(path, "kernel_sha256", strrep("0", 64L))
  withr::local_options(list(sibswift.h3_family_model_record = path))
  fixture <- h3_test_fixture(2L, 3L)
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  declined <- h3_test_build(fixture, "assembly", h3_test_cache())
  expect_identical(declined$status$r, 1L)
  expect_identical(declined$status$assembly, 0L)
  expect_true(any(grepl("digest does not match", declined$status$reasons)))
  expect_h3_model_same(reference$model, declined$model)
})
