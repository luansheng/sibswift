.fs_auto_exact <- function(x, y) {
  if (!identical(x, y, num.eq = FALSE, single.NA = FALSE)) {
    return(FALSE)
  }
  same_bytes <- function(a, b) {
    if (is.double(a)) {
      av <- a
      bv <- b
      attributes(av) <- attributes(bv) <- NULL
      if (!identical(writeBin(av, raw(), size = 8L), writeBin(bv, raw(), size = 8L))) {
        return(FALSE)
      }
    }
    if (is.list(a) && !all(vapply(seq_along(a), function(i) same_bytes(a[[i]], b[[i]]), logical(1)))) {
      return(FALSE)
    }
    aa <- attributes(a)
    bb <- attributes(b)
    is.null(aa) || all(vapply(seq_along(aa), function(i) same_bytes(aa[[i]], bb[[i]]), logical(1)))
  }
  same_bytes(x, y)
}

.fs_auto_genotype <- function() {
  matrix(rep(c(0, 0, 1, 2), 7L), 4L, 7L, dimnames = list(LETTERS[1:4], paste0("M", 1:7)))
}

test_that("ordinary public reconstruction admits once and restores its route", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native envelope is unverified on this host")
  force_native_siblings()
  expect_null(.fs_fused_state$pointer)
  g <- .fs_auto_genotype()
  original_check <- .fs_fused_check
  original_core <- .fs_core
  count <- 0L
  reached <- FALSE
  local_mocked_bindings(.fs_fused_check = function(...) {
    count <<- count + 1L
    original_check(...)
  }, .fs_core = function(...) {
    expect_false(is.null(.fs_fused_state$pointer))
    reached <<- TRUE
    local_mocked_bindings(.fs_logsumexp2_r = function(...) stop("R_FALLBACK_SENTINEL"), .package = "sibswift")
    original_core(...)
  }, .package = "sibswift")
  result <- sibswift_reconstruct_sibs(g, pairs = "all", verbose = FALSE)
  expect_s3_class(result, "sibswift_fs_reconstruction")
  expect_true(reached)
  expect_identical(count, 1L)
  expect_null(.fs_fused_state$pointer)
  expect_false(exists(".fs_fused_candidate", asNamespace("sibswift"), inherits = FALSE))
})

test_that("rejected metadata and admission errors use R without retaining state", {
  g <- .fs_auto_genotype()
  local_mocked_bindings(.fs_fused_check = function(...) stop("ADMISSION_FAILURE"), .package = "sibswift")
  expect_no_error(sibswift_reconstruct_sibs(g, pairs = "all", verbose = FALSE))
  expect_null(.fs_fused_state$pointer)
  local_mocked_bindings(.fs_fused_info = function() NULL, .package = "sibswift")
  expect_true(.fs_auto_exact(.fs_logsumexp2(matrix(c(0, -53, -53), 1L)),
                             .fs_logsumexp2_r(matrix(c(0, -53, -53), 1L))))
})

test_that("nested rejected reconstruction never inherits an outer native pointer", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native envelope is unverified on this host")
  force_native_siblings()
  g <- .fs_auto_genotype()
  original_check <- .fs_fused_check
  original_core <- .fs_core
  calls <- 0L
  inside <- FALSE
  observed <- logical()
  local_mocked_bindings(.fs_fused_check = function(...) {
    calls <<- calls + 1L
    if (calls == 2L) return(list(eligible = FALSE, pointer = NULL, reason = "nested_rejection"))
    original_check(...)
  }, .fs_core = function(...) {
    observed <<- c(observed, !is.null(.fs_fused_state$pointer))
    if (!inside) {
      parent <- .fs_fused_state$pointer
      inside <<- TRUE
      nested <- sibswift_reconstruct_sibs(g, pairs = "none", verbose = FALSE)
      expect_s3_class(nested, "sibswift_fs_reconstruction")
      inside <<- FALSE
      expect_identical(.fs_fused_state$pointer, parent)
    }
    original_core(...)
  }, .package = "sibswift")
  expect_no_error(sibswift_reconstruct_sibs(g, pairs = "all", verbose = FALSE))
  expect_identical(observed, c(TRUE, FALSE))
  expect_identical(calls, 2L)
  expect_null(.fs_fused_state$pointer)
})

test_that("nested errors, public validation errors and interrupts clean up scopes", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native envelope is unverified on this host")
  force_native_siblings()
  g <- .fs_auto_genotype()
  original_core <- .fs_core
  inside <- FALSE
  local_mocked_bindings(.fs_core = function(...) {
    if (inside) stop("NESTED_CORE_FAILURE")
    parent <- .fs_fused_state$pointer
    inside <<- TRUE
    tryCatch(sibswift_reconstruct_sibs(g, verbose = FALSE), error = function(e) NULL)
    inside <<- FALSE
    expect_identical(.fs_fused_state$pointer, parent)
    original_core(...)
  }, .package = "sibswift")
  expect_no_error(sibswift_reconstruct_sibs(g, verbose = FALSE))
  expect_null(.fs_fused_state$pointer)
  expect_error(sibswift_reconstruct_sibs(g, pairs = "invalid", verbose = FALSE))
  expect_null(.fs_fused_state$pointer)
})

test_that("an interrupt unwinds automatic admission and later R calls remain safe", {
  g <- .fs_auto_genotype()
  local_mocked_bindings(.fs_core = function(...) {
    stop(structure(list(message = "TEST_INTERRUPT"), class = c("interrupt", "condition")))
  }, .package = "sibswift")
  caught <- tryCatch(sibswift_reconstruct_sibs(g, verbose = FALSE), interrupt = function(e) TRUE)
  expect_true(caught)
  expect_null(.fs_fused_state$pointer)
  expect_true(.fs_auto_exact(.fs_logsumexp2(matrix(c(0, -53, -53), 1L)),
                             .fs_logsumexp2_r(matrix(c(0, -53, -53), 1L))))
})

test_that("consecutive calls with changed data and marker order do not share a route", {
  g <- .fs_auto_genotype()
  for (input in list(g, 2 - g, g[, rev(seq_len(ncol(g))), drop = FALSE], g[1L, , drop = FALSE])) {
    expect_no_error(sibswift_reconstruct_sibs(input, pairs = "all", verbose = FALSE))
    expect_null(.fs_fused_state$pointer)
  }
})

test_that("auto warns and falls back while cpp stops and R is explicit", {
  g <- .fs_auto_genotype()
  local_mocked_bindings(.fs_pair_capability = function() {
    list(eligible = FALSE, reason = "test_pair_failure", pointer = NULL,
         certified = FALSE, probe = NULL, info = NULL, backend = NULL,
         capability = NULL)
  }, .package = "sibswift")

  warned <- NULL
  result <- withCallingHandlers(
    sibswift_reconstruct_sibs(g, pairs = "all", verbose = FALSE),
    warning = function(w) {
      message <- conditionMessage(w)
      if (grepl("Native C\\+\\+ backend unavailable", message)) warned <<- message
      invokeRestart("muffleWarning")
    }
  )
  expect_match(warned, "Native C\\+\\+ backend unavailable")
  expect_match(warned, "test_pair_failure")
  expect_identical(result$params$reduction_backend, "R")
  expect_identical(result$params$backend_requested, "auto")
  expect_identical(result$params$native_status$dispatch, "R")
  expect_identical(result$params$native_status$reason, "test_pair_failure")
  expect_match(result$params$native_status$warning, "test_pair_failure")
  expect_match(result$params$native_status$warning, "slower")
  expect_identical(result$params$native_status$probes$pair$reason, "test_pair_failure")

  expect_error(
    sibswift_reconstruct_sibs(g, pairs = "all", control = list(backend = "cpp"), verbose = FALSE),
    "C\\+\\+ backend requested but native admission failed"
  )

  explicit <- sibswift_reconstruct_sibs(
    g, pairs = "all", control = list(backend = "R"), verbose = FALSE
  )
  expect_identical(explicit$params$reduction_backend, "R")
  expect_identical(explicit$params$backend_requested, "R")
  expect_identical(explicit$params$native_status$reason, "backend_requested_R")
  expect_null(explicit$params$native_status$warning)
})

test_that("backend validation rejects unknown values before core work", {
  g <- .fs_auto_genotype()
  expect_error(
    sibswift_reconstruct_sibs(g, control = list(backend = c("auto", "R")), verbose = FALSE),
    "backend"
  )
  expect_error(
    sibswift_reconstruct_sibs(g, control = list(backend = NA_character_), verbose = FALSE),
    "backend"
  )
  expect_error(
    sibswift_reconstruct_sibs(g, control = list(backend = "native"), verbose = FALSE),
    "backend"
  )
})

test_that("admitted automatic reconstruction preserves the caller RNG", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native envelope is unverified on this host")
  skip_if_not(isTRUE(.fs_pair_capability()$eligible), "Native pair probe is not admitted")
  skip_if_not(isTRUE(.fs_split_capability()$eligible), "Native split probe is not admitted")
  g <- .fs_auto_genotype()
  set.seed(42)
  seed <- .Random.seed
  expected <- stats::runif(3L)
  set.seed(42)
  suppressWarnings(sibswift_reconstruct_sibs(g, pairs = "all", verbose = FALSE))
  expect_identical(.Random.seed, seed)
  expect_identical(stats::runif(3L), expected)
})
