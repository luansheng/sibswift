# Static H3 dispatch: option, native symbol, build safety and input range.
# Numerical comparisons are in test-h3-model.R.

h3_qualification_messages <- function(code) {
  messages <- character(0)
  withCallingHandlers(
    code,
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  messages
}

test_that("the backend option and static stage follow the stated rules", {
  h3_test_kernel()
  expect_error(
    withr::with_options(
      list(sibswift.h3_family_model = "bogus"),
      h3_test_build(h3_test_fixture(2L, 3L), NULL, h3_test_cache())
    ),
    "must be one of"
  )
  expect_identical(.h3_static_stage("r", 2L, 3L, 0L), "")
  expect_match(
    .h3_static_stage("assembly", 0L, 3L, 0L),
    "empty"
  )
  expect_identical(
    .h3_static_stage("assembly", 2L, 3L, 0L),
    NULL
  )
  too_wide <- ceiling(.Machine$integer.max / 9) + 1
  expect_match(
    .h3_static_stage("assembly", too_wide, 1L, 0L),
    "addressable"
  )
})

test_that("auto uses the compiled H3 stage on this platform", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(2L, 3L)
  reference <- h3_test_build(fixture, "r", h3_test_cache())
  automatic <- h3_test_build(fixture, "auto", h3_test_cache())
  expect_identical(automatic$status$assembly, 1L)
  expect_identical(automatic$status$fallback, 0L)
  expect_identical(automatic$status$r, 0L)
  expect_h3_model_same(reference$model, automatic$model)
})

test_that("build safety stops every native H3 request, auto included", {
  h3_test_kernel()
  fixture <- h3_test_fixture(2L, 3L)
  testthat::local_mocked_bindings(
    .h3_compile_fp_safe = function() FALSE,
    .package = test_pkg_name()
  )
  .h3_reset()
  expect_error(
    h3_test_build(fixture, "auto", h3_test_cache(), reset = FALSE),
    "relaxed floating-point"
  )
  expect_error(
    h3_test_build(fixture, "auto", h3_test_cache(), reset = FALSE),
    "relaxed floating-point"
  )
  expect_error(
    h3_test_build(fixture, "auto", cache = NULL, reset = FALSE),
    "relaxed floating-point"
  )
  expect_identical(.h3_status()$r, 0L)
  expect_identical(.h3_status()$fallback, 0L)
  expect_error(
    h3_test_build(fixture, "assembly", h3_test_cache(), reset = FALSE),
    "relaxed floating-point"
  )
  expect_error(
    h3_test_build(fixture, "full", h3_test_cache(), reset = FALSE),
    "relaxed floating-point"
  )
})

test_that("native stages also use the ordinary build path", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(2L, 3L)
  reference <- h3_test_build(fixture, "r", cache = NULL)
  for (backend in c("assembly", "full")) {
    kernel <- h3_test_build(fixture, backend, cache = NULL)
    expect_identical(kernel$status[[backend]], 1L, info = backend)
    expect_identical(kernel$status$fallback, 0L, info = backend)
    expect_identical(kernel$status$r, 0L, info = backend)
    expect_h3_model_same(reference$model, kernel$model)
  }
})

test_that("H3 input-contract stages keep the supported-input message", {
  expect_true(all(vapply(
    .h3_input_contract_reasons, .h3_input_contract_stage, logical(1L)
  )))
  expect_false(.h3_input_contract_stage(
    "the `h3_family_model_cpp` symbol is not available in this installation"
  ))
})

test_that("an H3 native boundary failure stops instead of falling back", {
  .h3_reset()
  handle <- new.env(parent = emptyenv())
  handle$active <- TRUE
  handle$reason <- NULL
  error <- tryCatch(
    .h3_fall_back(handle, "test H3 boundary"),
    error = function(e) conditionMessage(e)
  )
  expect_match(error, "test H3 boundary")
  expect_false(grepl("Reinstall|toolchain", error, ignore.case = TRUE))
  expect_false(handle$active)
  expect_identical(.h3_status()$fallback, 0L)
})

test_that("matprod no longer decides H3 dispatch", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(4L, 3L, "two_parent", n_ref_sib = 2L)
  withr::local_options(list(matprod = "default"))
  default <- h3_test_build(fixture, "full", h3_test_cache())
  expect_identical(default$status$full, 1L)
  expect_identical(default$status$fallback, 0L)

  withr::with_options(list(matprod = "internal"), {
    internal <- h3_test_build(fixture, "full", h3_test_cache())
  })
  expect_identical(internal$status$full, 1L)
  expect_identical(internal$status$fallback, 0L)

  # Neither native stage calls BLAS, so the R/C++ comparison is byte-exact
  # under both values; `test-h3-model.R` covers the full stage.
  for (value in c("default", "internal")) {
    withr::with_options(list(matprod = value), {
      reference <- h3_test_build(fixture, "r", h3_test_cache())
      kernel <- h3_test_build(fixture, "assembly", h3_test_cache())
    })
    expect_h3_model_same(reference$model, kernel$model)
  }
})

test_that("the default uses the native kernel and does not prompt", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(2L, 3L)
  withr::local_options(list(sibswift.h3_family_model = NULL))
  messages <- h3_qualification_messages({
    result <- h3_test_build(fixture, NULL, h3_test_cache())
  })
  expect_length(messages, 0L)
  expect_identical(result$status$r, 0L)
  expect_identical(result$status$assembly, 1L)
})

test_that("H3 status is static, does not prompt, and does not change counts", {
  h3_test_kernel()
  .h3_reset()
  before <- .h3_status()
  status <- NULL
  messages <- h3_qualification_messages({
    status <- .h3_native_status()
  })
  after <- .h3_status()
  expect_length(messages, 0L)
  expect_identical(after$builds, before$builds)
  expect_named(status, c(
    "requested", "dispatch", "eligible", "reason", "reasons",
    "symbol_available", "compile_fp_safe", "counts_scope", "builds",
    "assembly", "full", "fallback", "r"
  ))
  expect_identical(status$requested, "auto")
  expect_identical(status$dispatch, "cpp_h3")
  expect_true(status$eligible)
  expect_true(status$symbol_available)
  expect_true(status$compile_fp_safe)
  expect_identical(status$counts_scope, "session")

  withr::with_options(list(sibswift.h3_family_model = "r"), {
    explicit_r <- .h3_native_status()
  })
  expect_identical(explicit_r$dispatch, "R")
  expect_true(explicit_r$eligible)
})
